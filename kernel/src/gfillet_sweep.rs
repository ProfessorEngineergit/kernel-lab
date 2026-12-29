//! Blend segments whose section changes along the edge: the elliptical edge between a plane and a
//! cylinder standing oblique to it.
//!
//! Fillet: the ball's centre lies on the plane set back by the radius and on the cylinder of radius
//! R - r (R + r in a hole): an ellipse. The points of contact, straight across from it on both
//! faces, are ellipses too, all three with the angle about the cylinder's axis as parameter. Only
//! the surface between them (the arc from one contact to the other) is not exact: a cubic Hermite
//! fit along the angle, the arcs exact as rational quadratics.
//!
//! Where a contact line would run into a hole, the ball rolls on the hole's rim instead: `roll`.
//!
//! Chamfer: the two points at the given distance from the edge in the plane across it, as OCCT
//! defines it on curved edges; both contact lines and the ruled surface between them are fitted.

use crate::geom::*;

type R<T> = Result<T, String>;

/// A segment with a changing section, as geometry ready for the topology: everything runs forward.
#[derive(Clone, Debug)]
pub(crate) struct Sweep {
    /// Contact lines on the two faces and the parameter range they share with the surface's u.
    pub lines: [Curve; 2],
    pub t: [f64; 2],
    /// The part of either line in use: less than `t` where the blend ends at a wall (`cut`).
    pub lt: [[f64; 2]; 2],
    /// Where the blend ends at a wall: the curve there, from the first contact to the second.
    pub cut: [Option<(Curve, f64, f64)>; 2],
    /// The end's further curves, where it leads over several walls.
    pub also: [Vec<(Curve, f64, f64)>; 2],
    pub surf: Surface,
    pub rev: bool,
    /// Contacts at the start and the end; the ball's centre there.
    pub ends: [[P3; 2]; 2],
    pub mid: [Option<P3>; 2],
    /// How far the fitted lines and surface may lie from the true ones, where that is more than usual.
    pub off: f64,
}

/// The edge of a blend with changing section: plane and cylinder in run order (left, right).
pub(crate) struct Host {
    /// Which of the two faces is the plane.
    pub plane: usize,
    pub pax: Ax,
    /// Outward normal of the plane's face.
    pub n: P3,
    pub cax: Ax,
    pub r: f64,
    /// +1 where the cylinder's face looks away from its axis, -1 in a hole.
    pub side: f64,
}

/// A homogeneous curve (x w, y w, z w, w) through the values of f, cubic C1 on m equal spans.
fn hermite(f: &dyn Fn(f64) -> [f64; 4], t: [f64; 2], m: usize) -> Vec<[f64; 4]> {
    let h = (t[1] - t[0]) / m as f64;
    let e = 1e-2 * h;
    let der = |x: f64| {
        let (a, b, c, d) = (f(x - 2.0 * e), f(x - e), f(x + e), f(x + 2.0 * e));
        [0, 1, 2, 3].map(|i| (a[i] - 8.0 * b[i] + 8.0 * c[i] - d[i]) / (12.0 * e))
    };
    let mut p = Vec::with_capacity(2 * m + 2);
    for k in 0..=m {
        let x = if k == m { t[1] } else { t[0] + h * k as f64 };
        let (v, d) = (f(x), der(x));
        if k == 0 {
            p.push(v);
        } else {
            p.push([0, 1, 2, 3].map(|i| v[i] - d[i] * h / 3.0));
        }
        if k == m {
            p.push(v);
        } else {
            p.push([0, 1, 2, 3].map(|i| v[i] + d[i] * h / 3.0));
        }
    }
    p
}

fn knots(t: [f64; 2], m: usize) -> (Vec<f64>, Vec<usize>) {
    let k: Vec<f64> = (0..=m).map(|k| if k == m { t[1] } else { t[0] + (t[1] - t[0]) * k as f64 / m as f64 }).collect();
    let mut mu = vec![2; m + 1];
    mu[0] = 4;
    mu[m] = 4;
    (k, mu)
}

/// The value of the fitted homogeneous curve in the middle of span k.
fn middle(p: &[[f64; 4]], k: usize) -> [f64; 4] {
    // Knots carry multiplicity 2: the joint pole between spans is the mean of its neighbours.
    let last = p.len() / 2 - 2;
    let at = |j: usize| [0, 1, 2, 3].map(|i| 0.5 * (p[2 * j][i] + p[2 * j + 1][i]));
    let a = if k == 0 { p[0] } else { at(k) };
    let d = if k == last { p[p.len() - 1] } else { at(k + 1) };
    let (b, c) = (p[2 * k + 1], p[2 * k + 2]);
    [0, 1, 2, 3].map(|i| (a[i] + 3.0 * b[i] + 3.0 * c[i] + d[i]) / 8.0)
}

/// Fits several homogeneous curves on common knots, to `tol` at the middles of the spans.
fn fit(f: &[&dyn Fn(f64) -> [f64; 4]], t: [f64; 2], tol: f64) -> R<(Vec<Vec<[f64; 4]>>, usize)> {
    let (mut m, mut was) = (4, [f64::INFINITY; 2]);
    while m <= 256 {
        let p: Vec<Vec<[f64; 4]>> = f.iter().map(|g| hermite(g, t, m)).collect();
        let worst = p.iter().zip(f).flat_map(|(p, g)| (0..m).map(move |k| {
            let (a, b) = (middle(p, k), g(t[0] + (t[1] - t[0]) * (k as f64 + 0.5) / m as f64));
            let q = [0, 1, 2].map(|i| a[i] / a[3] - b[i] / b[3]);
            len(q).max((a[3] - b[3]).abs())
        })).fold(0.0, f64::max);
        if !worst.is_finite() {
            break;
        }
        if worst < tol {
            return Ok((p, m));
        }
        // Halved spans leave a sixteenth of the error of a smooth curve; what would need far more than that
        // up to the last halving does not come.
        if m >= 32 && worst * f64::powi(1.0 / 64.0, (256 / m).ilog2() as i32) > tol {
            break;
        }
        // Nor what has a corner: twice in a row, halved spans left it half as large at best.
        if worst > 0.4 * was[0] && was[0] > 0.4 * was[1] && worst * f64::powi(0.25, (256 / m).ilog2() as i32) > tol && !crate::budget::env_on!("BZK_NO_FIT_SOONER") {
            break;
        }
        was = [worst, was[0]];
        crate::budget::check("blend")?;
        m *= 2;
    }
    Err("blend: the changing section does not converge".into())
}

/// The surface of rational arcs across, given by their three poles along the range t.
pub(crate) fn sections(f: [&dyn Fn(f64) -> [f64; 4]; 3], t: [f64; 2], tol: f64) -> R<Surface> {
    let (p, spans) = fit(&f, t, tol)?;
    let (k, mu) = knots(t, spans);
    let pw: Vec<[f64; 4]> = (0..p[0].len()).flat_map(|r| [p[0][r], p[1][r], p[2][r]]).collect();
    Ok(Surface::Nurbs(Shared::new(NurbsS::new(Knots::from_mults(3, &k, &mu), Knots::from_mults(2, &[0.0, 1.0], &[3, 3]), pw, true, tol))))
}

pub(crate) fn hom(p: P3, w: f64) -> [f64; 4] {
    [p[0] * w, p[1] * w, p[2] * w, w]
}

impl Host {
    /// The curve o + a cos t + b sin t that keeps height h over the plane on the cylinder of radius
    /// q about the axis: its centre, a, b, with x along the plane's normal across the axis, y so that
    /// the angle runs forward (`turn`).
    pub(crate) fn oval(&self, h: f64, q: f64, turn: f64) -> R<(P3, P3, P3, Ax)> {
        let z = mul(self.cax.z, turn);
        let zn = dot(z, self.n);
        if zn.abs() < 0.2 {
            return Err("blend: a cylinder too oblique to the plane".into());
        }
        let np = sub(self.n, mul(z, zn));
        let l = len(np);
        let x = if l > 1e-9 { mul(np, 1.0 / l) } else { self.cax.x };
        let y = cross(z, x);
        let l = if l > 1e-9 { l } else { 0.0 };
        let o = madd(self.cax.o, z, (h - dot(sub(self.cax.o, self.pax.o), self.n)) / zn);
        Ok((o, add(mul(x, q), mul(z, -l / zn * q)), mul(y, q), Ax { o, z, x, y }))
    }

    fn angle(fr: &Ax, p: P3) -> f64 {
        let q = fr.local(p);
        q[1].atan2(q[0])
    }

    /// The range of angles from pa to pb, turning with direction `tan` at pa; the turn's sign.
    pub(crate) fn range(&self, pa: P3, pb: P3, tan: P3) -> R<(f64, [f64; 2])> {
        let turn = if dot(cross(self.cax.z, sub(pa, self.cax.o)), tan) > 0.0 { 1.0 } else { -1.0 };
        let fr = self.oval(0.0, self.r, turn)?.3;
        let (a, mut b) = (Self::angle(&fr, pa), Self::angle(&fr, pb));
        while b <= a + 1e-9 {
            b += std::f64::consts::TAU;
        }
        if b - a > 0.95 * std::f64::consts::TAU {
            return Err("blend: a run goes nearly all the way round a cylinder".into());
        }
        Ok((turn, [a, b]))
    }

    /// The rolling ball along the edge from pa to pb.
    /// `walls`: a face the blend runs up to at either end, as a function that is zero on it.
    pub(crate) fn fillet(&self, pa: P3, pb: P3, tan: P3, size: f64, tol: f64, walls: [Option<&dyn Fn(P3) -> f64>; 2]) -> R<Sweep> {
        let (turn, own) = self.range(pa, pb, tan)?;
        let q = self.r - self.side * size;
        if q < 1e-3 * self.r {
            return Err("blend: the ball does not fit into a rounded corner".into());
        }
        let (o, a, b, fr) = self.oval(-size, q, turn)?;
        if self.side < 0.0 && size > 0.9 * dot(b, b) / len(a) {
            return Err("blend: the ball does not fit round a hole".into());
        }
        let ellipse = |o: P3, a: P3, b: P3| {
            let (la, lb) = (len(a), len(b));
            let ax = Ax { o, z: cross(mul(a, 1.0 / la), mul(b, 1.0 / lb)), x: mul(a, 1.0 / la), y: mul(b, 1.0 / lb) };
            if la - lb < 1e-12 * la { Curve::Circle { ax, r: lb } } else { Curve::Ellipse { ax, a: la, b: lb } }
        };
        let k = self.side * size;
        // The contact on the plane straight above the centre; on the cylinder straight out from it.
        let on = [ellipse(madd(o, self.n, size), a, b), ellipse(o, madd(a, fr.x, k), madd(b, fr.y, k))];
        let c = |t: f64| add(o, add(mul(a, t.cos()), mul(b, t.sin())));
        let m = |t: f64| {
            // The arc's middle pole and its weight: half the angle between the radii.
            let e = add(mul(fr.x, self.side * t.cos()), mul(fr.y, self.side * t.sin()));
            let s = add(self.n, e);
            let w = 0.5 * len(s);
            (madd(c(t), s, 0.5 * size / (w * w)), w)
        };
        // The point at x (0 to 1) across the arc from the first face's contact to the second's.
        let on_arc = |t: f64, x: f64| {
            let e = add(mul(fr.x, self.side * t.cos()), mul(fr.y, self.side * t.sin()));
            let (u, v) = if self.plane == 0 { (self.n, e) } else { (e, self.n) };
            let w = unit(sub(v, mul(u, dot(u, v))));
            let (sa, ca) = (x * dot(v, w).atan2(dot(u, v))).sin_cos();
            madd(madd(c(t), u, size * ca), w, size * sa)
        };
        let (mut t, mut lt) = (own, [own; 2]);
        let mut cut = [None, None];
        for (k, wall) in walls.iter().enumerate() {
            let Some(wall) = wall else { continue };
            let k_end = k;
            // Where the arcs' points at x meet the wall, by Newton from a neighbour.
            let newton = |x: f64, near: f64| {
                let f = |t: f64| wall(on_arc(t, x));
                let mut t = near;
                for _ in 0..50 {
                    let h = 1e-6;
                    let dt = f(t) * 2.0 * h / (f(t + h) - f(t - h));
                    if !dt.is_finite() || dt.abs() > 0.5 || (t - own[k]).abs() > 0.5 * (own[1] - own[0]).min(1.0) {
                        return f64::NAN;
                    }
                    t -= dt;
                    if dt.abs() < 1e-14 {
                        break;
                    }
                }
                if f(t).abs() < 1e-12 * (1.0 + self.r + size) { t } else { f64::NAN }
            };
            // A short edge that comes to the wall steeply: its blend goes on well beyond it. The nearest place.
            let meet = |x: f64, near: f64| {
                let t = newton(x, near);
                if !t.is_nan() || crate::budget::env_on!("BZK_NO_SWEEP_WALL") {
                    return t;
                }
                let f = |t: f64| wall(on_arc(t, x));
                let f0 = f(near);
                for k in 1..=60 {
                    // On the run first: that is where the blend comes to the wall.
                    for h in if k_end == 0 || crate::budget::env_on!("BZK_NO_SWEEP_TOUCH") { [0.025, -0.025] } else { [-0.025, 0.025] } {
                        let (a, b) = (near + h * (k - 1) as f64, near + h * k as f64);
                        if (b - own[k_end]).abs() > 1.5 || f(b) * f0 > 0.0 {
                            continue;
                        }
                        let (mut lo, mut hi) = (a, b);
                        for _ in 0..80 {
                            let m = 0.5 * (lo + hi);
                            if f(m) * f0 > 0.0 { lo = m } else { hi = m }
                        }
                        return 0.5 * (lo + hi);
                    }
                }
                f64::NAN
            };
            const M: usize = 32;
            // Where a contact line only touches the wall, as on a round that goes over into it, the ball does
            // too: hardly any place is told there, and it is taken from those some way off.
            let touches = |x: f64| {
                let f = |t: f64| wall(on_arc(t, x));
                let h = 1e-4;
                f(own[k]).abs() < 1e-10 * (1.0 + self.r + size) && (f(own[k] + h) - f(own[k] - h)).abs() < 1e-6 * h * (self.r + size) && !crate::budget::env_on!("BZK_NO_SWEEP_TOUCH")
            };
            let touch = [touches(0.0), touches(1.0)];
            const NEAR: f64 = 4e-3;
            let place = |x: f64, near: f64| {
                let Some(e) = [0.0, 1.0].into_iter().zip(touch).find(|&(e, on)| on && (x - e).abs() < NEAR).map(|x| x.0) else { return meet(x, near) };
                if x == e {
                    return own[k];
                }
                let to = if e == 0.0 { NEAR } else { -NEAR };
                let (mut p, mut last) = ([(e, own[k]); 5], near);
                for j in (1..5).rev() {
                    let y = e + to * j as f64;
                    last = meet(y, last);
                    p[j] = (y, last);
                }
                (0..5).map(|i| p[i].1 * (0..5).filter(|&j| j != i).map(|j| (x - p[j].0) / (p[i].0 - p[j].0)).product::<f64>()).sum()
            };
            let mut row = vec![place(0.0, own[k])];
            // From where it touches, back along the run.
            if touch[0] {
                row[0] += if k == 0 { 0.1 } else { -0.1 };
            }
            for j in 1..=M {
                row.push(place(j as f64 / M as f64, row[j - 1]));
            }
            if touch[0] {
                row[0] = own[k];
            }
            if row.iter().any(|x| x.is_nan()) {
                return Err("blend: a blend with a changing section does not reach the end's wall".into());
            }
            let (lo, hi) = row.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &x| (a.0.min(x), a.1.max(x)));
            // The surface goes on a little past the outermost point.
            let more = 0.05 * (hi - lo);
            t[k] = if k == 0 { lo - more } else { hi + more };
            for i in 0..2 {
                lt[i][k] = row[i * M];
            }
            // (Never from the place where it touches.)
            let from = |x: f64| ((x * M as f64).round().max(0.0) as usize).clamp(touch[0] as usize, M - touch[1] as usize);
            cut[k] = Some(through(&|x: f64| on_arc(place(x, row[from(x)]), x), tol)?);
        }
        if (0..2).any(|i| lt[i][1] - lt[i][0] < 1e-3 * (own[1] - own[0])) {
            return Err("blend: the ends of a blend meet".into());
        }
        if (0..=32).any(|k| m(t[0] + (t[1] - t[0]) * k as f64 / 32.0).1 < 0.2) {
            return Err("blend: the faces at a rounded corner nearly fold back".into());
        }
        let (i, j) = (self.plane, 1 - self.plane);
        let ca = |t: f64| hom(on[i].at(t), 1.0);
        let cb = |t: f64| hom(on[j].at(t), 1.0);
        let cm = |t: f64| {
            let (p, w) = m(t);
            hom(p, w)
        };
        let surf = sections([&ca, &cm, &cb], t, tol)?;
        let tm = 0.5 * (t[0] + t[1]);
        let rev = dot(surf.normal(tm, 0.5), sub(surf.at(tm, 0.5), c(tm))) < 0.0;
        let lines = if self.plane == 0 { on } else { let [x, y] = on; [y, x] };
        let ends = [0, 1].map(|k| [lines[0].at(lt[0][k]), lines[1].at(lt[1][k])]);
        Ok(Sweep { ends, lines, t, lt, cut, also: Default::default(), surf, rev, mid: own.map(|t| Some(c(t))), off: 0.0 })
    }

    /// The two chamfer points at a point p of the guide with tangent d (unit): the plane's, then the
    /// one on the cylinder, or on the flat face `flat` (a point and its outward normal) beside it.
    fn chords(&self, p: P3, d: P3, size: f64, flat: Option<(P3, P3)>) -> Option<[P3; 2]> {
        // Into the plane's face: away from the material's outside on the left or right of the run.
        let s = if self.plane == 0 { 1.0 } else { -1.0 };
        let a = madd(p, unit(cross(self.n, d)), s * size);
        if let Some((o, n)) = flat {
            // The line of the face in the plane across d, and the point on it at the distance.
            let m = sub(n, mul(d, dot(n, d)));
            let foot = madd(p, m, dot(sub(o, p), n) / dot(m, m));
            let h = dist(foot, p);
            return (h < 0.5 * size).then(|| [a, madd(foot, unit(cross(n, d)), -s * (size * size - h * h).sqrt())]);
        }
        // On the cylinder: p + size (cos u + sin v) in the plane across d; u down into the face.
        let q = sub(p, self.cax.o);
        let rad = mul(unit(sub(q, mul(self.cax.z, dot(q, self.cax.z)))), self.side);
        let u = mul(unit(cross(rad, d)), -s);
        let v = cross(d, u);
        let at = |x: f64| add(p, add(mul(u, size * x.cos()), mul(v, size * x.sin())));
        let f = |x: f64| {
            let w = sub(at(x), self.cax.o);
            len(sub(w, mul(self.cax.z, dot(w, self.cax.z)))) - self.r
        };
        let mut x = 0.0;
        for _ in 0..60 {
            let h = 1e-6;
            let g = (f(x + h) - f(x - h)) / (2.0 * h);
            let dx = f(x) / g;
            if !dx.is_finite() || dx.abs() > 1.0 {
                return None;
            }
            x -= dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        (x.abs() < 1.0 && f(x).abs() < 1e-12 * (1.0 + self.r)).then(|| [a, at(x)])
    }

    fn chamfer(&self, guide: &dyn Fn(f64) -> (P3, P3), t: [f64; 2], size: f64, tol: f64, flat: Option<(P3, P3)>) -> R<Sweep> {
        let bad = std::cell::Cell::new(false);
        let at = |t: f64| {
            let (p, d) = guide(t);
            self.chords(p, unit(d), size, flat).unwrap_or_else(|| {
                bad.set(true);
                [[f64::NAN; 3]; 2]
            })
        };
        // Rows in the order of the faces.
        let ca = |t: f64| hom(at(t)[self.plane], 1.0);
        let cb = |t: f64| hom(at(t)[1 - self.plane], 1.0);
        let r = fit(&[&ca, &cb], t, tol);
        if bad.get() {
            return Err("blend: a chamfer does not reach the face of a rounded corner".into());
        }
        let (p, spans) = r?;
        let (k, mu) = knots(t, spans);
        let line = |p: &[[f64; 4]]| {
            let q: Vec<P3> = p.iter().map(|x| [x[0], x[1], x[2]]).collect();
            Curve::Nurbs(Shared::new(Nurbs::new(3, &q, None, &k, &mu)))
        };
        let lines = [line(&p[0]), line(&p[1])];
        let pw: Vec<[f64; 4]> = (0..p[0].len()).flat_map(|r| [p[0][r], p[1][r]]).collect();
        let surf = Surface::Nurbs(Shared::new(NurbsS::new(Knots::from_mults(3, &k, &mu), Knots::from_mults(1, &[0.0, 1.0], &[2, 2]), pw, false, tol)));
        let tm = 0.5 * (t[0] + t[1]);
        let rev = dot(surf.normal(tm, 0.5), sub(guide(tm).0, surf.at(tm, 0.5))) < 0.0;
        let ends = t.map(|t| [lines[0].at(t), lines[1].at(t)]);
        Ok(Sweep { ends, lines, t, lt: [t; 2], cut: [None, None], also: Default::default(), surf, rev, mid: [None; 2], off: 0.0 })
    }

    /// The edge from pa to pb as an ellipse by the angle: point and derivative; the angles.
    fn edge(&self, pa: P3, pb: P3, tan: P3) -> R<(impl Fn(f64) -> (P3, P3) + use<>, [f64; 2])> {
        let (turn, t) = self.range(pa, pb, tan)?;
        let (o, a, b, _) = self.oval(0.0, self.r, turn)?;
        let g = move |t: f64| {
            let (s, c) = t.sin_cos();
            (add(o, add(mul(a, c), mul(b, s))), add(mul(a, -s), mul(b, c)))
        };
        Ok((g, t))
    }

    /// The chamfer along the edge itself, or the part `t` of it; its second contact on the cylinder
    /// or on a flat face beside it.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn chamfer_edge(&self, pa: P3, pb: P3, tan: P3, size: f64, tol: f64, t: Option<[f64; 2]>, flat: Option<(P3, P3)>) -> R<Sweep> {
        let (g, all) = self.edge(pa, pb, tan)?;
        self.chamfer(&g, t.unwrap_or(all), size, tol, flat)
    }

    /// The angle on the edge, from its end `end` on, where the chamfer's second contact comes from the
    /// flat face beside the cylinder onto it: its own angle about the axis is that of the end.
    pub(crate) fn chamfer_from(&self, pa: P3, pb: P3, tan: P3, size: f64, end: usize) -> R<f64> {
        let (g, t) = self.edge(pa, pb, tan)?;
        let fr = self.oval(0.0, self.r, self.range(pa, pb, tan)?.0)?.3;
        let sg = if end == 0 { 1.0 } else { -1.0 };
        let ahead = |x: f64| -> Option<f64> {
            let (p, d) = g(x);
            let d = Self::angle(&fr, self.chords(p, unit(d), size, None)?[1]) - t[end];
            Some(sg * (d - std::f64::consts::TAU * (d / std::f64::consts::TAU).round()))
        };
        let bad = "blend: a chamfer is too wide for a rounded corner";
        let (mut lo, mut hi) = (t[end], 0.5 * (t[0] + t[1]));
        if !(ahead(lo).ok_or(bad)? < 0.0 && ahead(hi).ok_or(bad)? > 0.0) {
            return Err(bad.into());
        }
        for _ in 0..100 {
            let m = 0.5 * (lo + hi);
            if ahead(m).ok_or(bad)? < 0.0 {
                lo = m;
            } else {
                hi = m;
            }
        }
        Ok(0.5 * (lo + hi))
    }

    /// The chamfer where the edge is still straight (point p, direction d, lengths t) but its second
    /// contact already lies on the cylinder.
    pub(crate) fn chamfer_line(&self, p: P3, d: P3, t: [f64; 2], size: f64, tol: f64) -> R<Sweep> {
        self.chamfer(&|x| (madd(p, d, x), d), t, size, tol, None)
    }

    /// Whether the edge's middle point lies on both surfaces, and the plane and the cylinder at p
    /// have the outward normals taken for them.
    pub(crate) fn holds(&self, p: P3, tol: f64) -> bool {
        let q = sub(p, self.cax.o);
        (len(sub(q, mul(self.cax.z, dot(q, self.cax.z)))) - self.r).abs() < tol && dot(sub(p, self.pax.o), self.n).abs() < tol
    }
}

/// A ball rolling between a rim (an edge it touches as it goes, `rim`) and a face: at parameter t
/// the rim's point, the ball's centre and its contact with the face. `side` says which of the two
/// blended faces has the rim. Everything runs forward with t.
pub(crate) fn roll(at: &dyn Fn(f64) -> [P3; 3], rim: Curve, side: usize, t: [f64; 2], size: f64, tol: f64) -> R<Sweep> {
    let row = |i: usize| move |x: f64| {
        let [q, _, b] = at(x);
        hom(if i == side { q } else { b }, 1.0)
    };
    let (ca, cb) = (row(0), row(1));
    let cm = |x: f64| {
        let [q, c, b] = at(x);
        let s = add(sub(q, c), sub(b, c));
        let w = 0.5 * len(s) / size;
        hom(madd(c, s, 0.5 / (w * w)), w)
    };
    let (p, spans) = fit(&[&ca, &cm, &cb], t, tol)?;
    if p[1].iter().any(|x| !(x[3] > 0.2)) {
        return Err("blend: a ball on a rim turns too far".into());
    }
    let (k, mu) = knots(t, spans);
    let pw: Vec<[f64; 4]> = (0..p[0].len()).flat_map(|r| [p[0][r], p[1][r], p[2][r]]).collect();
    let surf = Surface::Nurbs(Shared::new(NurbsS::new(Knots::from_mults(3, &k, &mu), Knots::from_mults(2, &[0.0, 1.0], &[3, 3]), pw, true, tol)));
    let tm = 0.5 * (t[0] + t[1]);
    let rev = dot(surf.normal(tm, 0.5), sub(surf.at(tm, 0.5), at(tm)[1])) < 0.0;
    let q: Vec<P3> = p[2 * (1 - side)].iter().map(|x| [x[0], x[1], x[2]]).collect();
    let other = Curve::Nurbs(Shared::new(Nurbs::new(3, &q, None, &k, &mu)));
    let lines = if side == 0 { [rim, other] } else { [other, rim] };
    let ends = t.map(|t| [lines[0].at(t), lines[1].at(t)]);
    Ok(Sweep { ends, lines, t, lt: [t; 2], cut: [None, None], also: Default::default(), surf, rev, mid: t.map(|t| Some(at(t)[1])), off: 0.0 })
}

/// A curve through the points f(x), x in [0, 1].
pub(crate) fn through(f: &dyn Fn(f64) -> P3, tol: f64) -> R<(Curve, f64, f64)> {
    let g = |x: f64| hom(f(x), 1.0);
    let (p, spans) = fit(&[&g], [0.0, 1.0], tol)?;
    let (k, mu) = knots([0.0, 1.0], spans);
    let q: Vec<P3> = p[0].iter().map(|x| [x[0], x[1], x[2]]).collect();
    Ok((Curve::Nurbs(Shared::new(Nurbs::new(3, &q, None, &k, &mu))), 0.0, 1.0))
}
