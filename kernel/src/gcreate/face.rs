//! Tools made from a face of a solid: a flat face pushed out, a band along the opening of a rim,
//! and a sketch wrapped round a cylinder.

use super::seg::{cubic, moments, Piece, R, TOL};
use super::{back, sweep, whole, Outline, Profile};
use crate::gbool::{boolean, BoolOp};
use crate::gbrep::GBrep;
use crate::geom::*;
use crate::gprim::cylinder_brep;
use std::f64::consts::PI;

/// An edge as pieces the sketch solids take: a spline as its cubic spans, or as cubics through
/// it where it is not one.
pub(crate) fn pieces(c: &Curve, t0: f64, t1: f64, out: &mut Vec<Piece>) -> R<()> {
    let Curve::Nurbs(n) = c else {
        out.push(match c {
            Curve::Line { .. } => Piece::line(c.at(t0), c.at(t1)),
            _ => Piece { c: c.clone(), t0, t1 }.normal(),
        });
        return Ok(());
    };
    let mut ts = vec![t0];
    ts.extend(n.kn.distinct().0.into_iter().filter(|&k| k > t0 + 1e-12 * (t1 - t0) && k < t1 - 1e-12 * (t1 - t0)));
    ts.push(t1);
    let mut todo: Vec<(f64, f64)> = ts.windows(2).rev().map(|w| (w[0], w[1])).collect();
    while let Some((a, b)) = todo.pop() {
        let h = b - a;
        // Speeds from inside the span: a knot may be a corner.
        let ((p, _), (q, _)) = (c.d1(a), c.d1(b));
        let (u, v) = (c.d1(a + 1e-9 * h).1, c.d1(b - 1e-9 * h).1);
        let k = [p, madd(p, u, h / 3.0), madd(q, v, -h / 3.0), q];
        let one = cubic(k);
        let off = (1..8).map(|i| i as f64 / 8.0).map(|s| dist(one.at(s), c.at(a + h * s))).fold(0.0, f64::max);
        if off > 0.05 * TOL && todo.len() < 4096 && h > 1e-9 * (t1 - t0) {
            todo.push((a + 0.5 * h, b));
            todo.push((a, a + 0.5 * h));
        } else {
            out.push(Piece { c: one, t0: 0.0, t1: 1.0 });
        }
    }
    Ok(())
}

/// Whether a spline of many spans runs on smoothly from each to the next.
fn runs_on(c: &Curve, t0: f64, t1: f64) -> bool {
    let Curve::Nurbs(n) = c else { return false };
    let ks: Vec<f64> = n.kn.distinct().0.into_iter().filter(|&k| k > t0 && k < t1).collect();
    let h = 1e-9 * (t1 - t0);
    !n.rational && n.kn.deg <= 7 && ks.len() >= 8 && ks.iter().all(|&k| {
        let (a, b) = (c.d1(k - h).1, c.d1(k + h).1);
        dist(c.at(k - h), c.at(k + h)) <= 4.0 * h * (len(a) + len(b)) && len(cross(a, b)) <= 1e-6 * len(a) * len(b) && dot(a, b) > 0.0
    })
}

/// A flat face as an outline about its outward normal.
pub(crate) fn outline(g: &GBrep, f: usize) -> R<Outline> { outline_of(g, f, false) }

/// The same; `whole`: a smooth spline of many spans stays one piece.
fn outline_of(g: &GBrep, f: usize, whole: bool) -> R<Outline> {
    let face = g.faces.get(f).ok_or("no such face")?;
    let Surface::Plane(a) = &face.surf else { return Err("that face is not flat".into()) };
    let ax = Ax::new(a.o, if face.rev { mul(a.z, -1.0) } else { a.z }, Some(a.x));
    let mut loops = Vec::new();
    for w in &face.wires {
        let mut l = Vec::new();
        for &(e, fw) in w {
            let ed = &g.edges[e];
            let c = ed.curve.as_ref().ok_or("an edge without a curve")?;
            let mut p = Vec::new();
            if whole && runs_on(c, ed.t0, ed.t1) {
                p.push(Piece { c: c.clone(), t0: ed.t0, t1: ed.t1 });
            } else {
                pieces(c, ed.t0, ed.t1, &mut p)?;
            }
            l.extend(if fw { p } else { back(&p) });
        }
        loops.push(l);
    }
    // The boundary loop is the one that runs round the face, whichever way it is stored.
    let area = |l: &Vec<Piece>| moments(std::slice::from_ref(l), &ax)[0];
    let outer = (0..loops.len()).max_by(|&i, &j| area(&loops[i]).abs().total_cmp(&area(&loops[j]).abs())).ok_or("a face without a boundary")?;
    loops.swap(0, outer);
    let shape = loops.iter().enumerate().map(|(k, l)| if (area(l) > 0.0) == (k == 0) { l.clone() } else { back(l) }).collect();
    Ok(Outline { ax, shapes: vec![shape] })
}

/// The flat face pushed along its outward normal by a signed distance.
pub fn extrude_face(g: &GBrep, f: usize, d: f64) -> R<GBrep> {
    if !crate::budget::env_on!("BZK_NO_WHOLE_SPLINE") && g.faces.get(f).is_some_and(|x| x.wires.iter().flatten().any(|u| {
        let ed = &g.edges[u.0];
        ed.curve.as_ref().is_some_and(|c| runs_on(c, ed.t0, ed.t1))
    })) {
        let s = outline_of(g, f, true)?;
        match sweep::straight(&s, mul(s.ax.z, d)) {
            Err(e) if crate::budget::debug_on() => eprintln!("pushed out with its splines whole: {e}"),
            Err(_) => {}
            ok => return ok,
        }
    }
    let s = outline(g, f)?;
    sweep::straight(&s, mul(s.ax.z, d))
}

/// The space within the loop w of the flat face f (its border), or round it (an opening) as far as `margin`,
/// from the face on along its outward normal by d.
pub(crate) fn over_loop(g: &GBrep, f: usize, w: usize, d: f64, margin: f64) -> R<GBrep> {
    let mut one = g.faces[f].clone();
    let whole = outline(g, f)?;
    one.wires = vec![one.wires.swap_remove(w)].into();
    let mut h = g.clone();
    h.faces[f] = one;
    // Alone it comes round as a border does.
    let alone = outline(&h, f)?;
    let ax = whole.ax;
    let mine = &alone.shapes[0][0];
    let border = {
        let p = mine[0].a();
        whole.shapes[0][0].iter().any(|x| dist(x.a(), p) < 1e-9)
    };
    let shape = if border {
        vec![mine.clone()]
    } else {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for q in mine.iter().flat_map(|x| (0..=16).map(|k| ax.local(x.c.at(x.t0 + (x.t1 - x.t0) * k as f64 / 16.0)))) {
            for k in 0..2 {
                lo[k] = lo[k].min(q[k] - margin);
                hi[k] = hi[k].max(q[k] + margin);
            }
        }
        let at = |x: f64, y: f64| add(ax.o, add(mul(ax.x, x), mul(ax.y, y)));
        let c = [at(lo[0], lo[1]), at(hi[0], lo[1]), at(hi[0], hi[1]), at(lo[0], hi[1])];
        vec![(0..4).map(|k| Piece::line(c[k], c[(k + 1) % 4])).collect(), back(mine)]
    };
    sweep::straight(&Outline { ax, shapes: vec![shape] }, mul(ax.z, d))
}

/// A band along the one opening of a flat face, from the opening's edge outwards by `width`, and
/// as high along the face's normal as `d` says.
pub fn along_rim(g: &GBrep, f: usize, width: f64, d: f64) -> R<GBrep> {
    if !(width > 10.0 * TOL) || !(d.abs() > 10.0 * TOL) {
        return Err("a band without a width or a height".into());
    }
    let s = outline(g, f)?;
    let [rim, hole] = s.shapes[0].as_slice() else {
        return Err("a rim is a flat face with one opening in it".into());
    };
    let plug = sweep::straight(&Outline { ax: s.ax, shapes: vec![vec![back(hole)]] }, mul(s.ax.z, d))?;
    let sides: Vec<usize> = (0..plug.faces.len()).filter(|&i| !matches!(&plug.faces[i].surf, Surface::Plane(a) if dot(a.z, s.ax.z).abs() > 1.0 - 1e-9)).collect();
    let grown = crate::gedit::edit(&plug, &sides, crate::gedit::Edit::Offset(width))?;
    // It stays inside the face: material is left outside it.
    let cap = (0..grown.faces.len())
        .find(|&i| matches!(&grown.faces[i].surf, Surface::Plane(a) if dot(a.z, s.ax.z).abs() > 1.0 - 1e-9 && dot(sub(a.o, s.ax.o), s.ax.z).abs() < 1e-6))
        .ok_or("no band along this rim")?;
    let edge = outline(&grown, cap)?.shapes[0][0].clone();
    if super::seg::simple(&[rim.clone(), edge.clone()], TOL).is_err() || super::seg::winding(rim, edge[0].a(), s.ax.z)? == 0 {
        return Err("a band wider than the wall round the opening".into());
    }
    boolean(&grown, &plug, BoolOp::Cut)
}

/// How far a wrapped outline's curves may lie from the true ones.
const WRAPPED: f64 = 1e-4;

/// A piece as seen after `at` moved its points (each with the speed there): a line where it stays
/// one, else as few cubics as will do.
fn bent(p: &Piece, at: &dyn Fn(P3, P3) -> (P3, P3), out: &mut Vec<Piece>) {
    let f = |t: f64| {
        let (q, d) = p.c.d1(t);
        at(q, d)
    };
    let (a, b) = (f(p.t0).0, f(p.t1).0);
    // The way along a line need not be even.
    let d = sub(b, a);
    let off = |q: P3| len(cross(sub(q, a), d)) / len(d);
    if p.is_line() && (1..8).all(|k| off(f(p.t0 + (p.t1 - p.t0) * k as f64 / 8.0).0) < 0.05 * TOL) {
        out.push(Piece::line(a, b));
        return;
    }
    let mut todo = vec![(p.t0, p.t1, 0)];
    while let Some((t0, t1, deep)) = todo.pop() {
        let h = t1 - t0;
        let ((a, u), (b, v)) = (f(t0), f(t1));
        // The handles that lead the cubic through the middle, whatever its speed there.
        let (uu, vv, uv) = (dot(u, u), dot(v, v), dot(u, v));
        let (by, det) = (mul(sub(f(t0 + 0.5 * h).0, mul(add(a, b), 0.5)), 8.0 / 3.0), uu * vv - uv * uv);
        let (i, k) = ((dot(by, u) * vv - dot(by, v) * uv) / det, (dot(by, u) * uv - dot(by, v) * uu) / det);
        let fair = |x: f64| x > 0.1 * h && x < h;
        let (i, k) = if det > 1e-9 * uu * vv && fair(i) && fair(k) { (i, k) } else { (h / 3.0, h / 3.0) };
        let one = cubic([a, madd(a, u, i), madd(b, v, -k), b]);
        let far = (1..8).map(|k| k as f64 / 8.0).any(|s| {
            let (q, mut t) = (one.at(s), t0 + h * s);
            for _ in 0..4 {
                let (x, d) = f(t);
                t = (t + dot(sub(q, x), d) / dot(d, d)).clamp(t0, t1);
            }
            dist(q, f(t).0) > WRAPPED
        });
        if far && deep < 10 {
            let m = t0 + 0.5 * h;
            todo.push((m, t1, deep + 1));
            todo.push((t0, m, deep + 1));
        } else {
            out.push(Piece { c: one, t0: 0.0, t1: 1.0 });
        }
    }
}

/// A sketch on a plane beside a cylinder (axis from o along the unit z for h, radius r), wrapped
/// round it: what is as wide across the plane is as long round the cylinder. Raised by a
/// positive depth, else as deep a groove.
pub fn round_tool(o: P3, z: P3, h: f64, r: f64, p: &Profile, depth: f64) -> R<GBrep> {
    if !(depth.abs() > 1e-6) {
        return Err("a wrap needs a height or a depth".into());
    }
    let s = Outline::new(p)?;
    let side = cross(z, s.ax.z);
    if len(side) < 1e-6 {
        return Err("draw what is wrapped on a plane beside the round face, not across its end".into());
    }
    let side = unit(side);
    // How far the plane stands from the axis.
    let above = dot(sub(s.ax.o, o), s.ax.z);
    if above.abs() <= r {
        return Err("draw what is wrapped on a plane outside the round face".into());
    }
    let mut shapes = Vec::new();
    // Where one curve was cut in cubics, or in arcs: it stays one wall.
    let mut inner = Vec::new();
    let one = |a: &Piece, b: &Piece| matches!((&a.c, &b.c), (Curve::Circle { ax, r }, Curve::Circle { ax: bx, r: q }) if dist(ax.o, bx.o) <= TOL && (r - q).abs() <= TOL);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for sh in &s.shapes {
        let mut out = Vec::new();
        for l in sh {
            let (mut ps, mut far) = (Vec::new(), 0.0f64);
            for (k, p) in l.iter().enumerate() {
                let from = ps.len() + (k == 0 || !one(&l[k - 1], p)) as usize;
                bent(p, &|q, d| {
                    let (x, dx) = (dot(sub(q, o), side), dot(d, side));
                    (madd(q, side, r * (x / r).sin() - x), madd(d, side, dx * (x / r).cos() - dx))
                }, &mut ps);
                inner.extend(ps.iter().skip(from).map(|p: &Piece| p.a()));
                let ([(x0, _), (x1, _)], [(a0, _), (a1, _)]) = (p.extent(side), p.extent(z));
                far = far.max(dot(o, side) - x0).max(x1 - dot(o, side));
                (lo, hi) = (lo.min(a0 - dot(o, z)), hi.max(a1 - dot(o, z)));
            }
            if far >= r * 0.5 * PI * 0.98 {
                return Err("this is wider than a quarter turn of the round face; make it smaller".into());
            }
            out.push(ps);
        }
        shapes.push(out);
    }
    if hi <= 0.0 || lo >= h {
        return Err("this lies past the end of the round face; move it onto the face".into());
    }
    let prism = sweep::straight(&whole::joined(Outline { ax: s.ax, shapes }, &inner), mul(s.ax.z, -above))?;
    let margin = r + (hi - lo);
    let rod = |r: f64, by: f64| cylinder_brep(madd(o, z, lo - margin * by), z, side, r, hi - lo + 2.0 * margin * by);
    let (outer, inner) = if depth > 0.0 { (r + depth, r) } else { (r, (r + depth).max(1e-3)) };
    if outer >= above.abs() {
        return Err("the sketch's plane is too near the round face for this height".into());
    }
    let near = boolean(&prism, &rod(outer, 1.0), BoolOp::Common)?;
    boolean(&near, &rod(inner, 1.25), BoolOp::Cut)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gcreate::Seg2;

    fn slab() -> GBrep {
        let l = |a, b| Seg2::Line { a, b };
        let outer = vec![l([0.0, 0.0], [40.0, 0.0]), l([40.0, 0.0], [40.0, 30.0]), l([40.0, 30.0], [0.0, 30.0]), l([0.0, 30.0], [0.0, 0.0])];
        let hole = vec![l([10.0, 10.0], [30.0, 10.0]), Seg2::Arc { a: [30.0, 10.0], m: [35.0, 15.0], b: [30.0, 20.0] }, l([30.0, 20.0], [10.0, 20.0]), l([10.0, 20.0], [10.0, 10.0])];
        super::super::extrude(&Profile { o: [0.0; 3], n: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], loops: vec![outer, hole] }, 5.0).unwrap()
    }
    fn volume(g: &GBrep) -> f64 { crate::gmass::props(g).unwrap().volume }
    fn up(g: &GBrep) -> usize {
        (0..g.faces.len()).find(|&f| matches!(&g.faces[f].surf, Surface::Plane(a) if (a.z[2] > 0.5) != g.faces[f].rev && a.z[2].abs() > 0.5 && a.o[2] > 4.0)).unwrap()
    }

    #[test]
    fn a_face_and_its_rim() {
        let g = slab();
        let f = up(&g);
        let hole = 200.0 + 0.5 * PI * 25.0;
        let t = extrude_face(&g, f, 3.0).unwrap();
        assert!((volume(&t) - 3.0 * (1200.0 - hole)).abs() < 1e-8);
        let b = along_rim(&g, f, 2.0, 1.0).unwrap();
        // Three straight sides, two mitred corners, a rounded end tangent to nothing.
        let v = volume(&b);
        assert!(v > 2.0 * (20.0 + 20.0 + 10.0 + 5.0 * PI) && v < 2.0 * (70.0 + 7.0 * PI), "{v}");
    }

    #[test]
    fn a_band_round_a_cylinder() {
        let l = |a, b| Seg2::Line { a, b };
        let p = Profile {
            o: [0.0, -30.0, 20.0],
            n: [0.0, -1.0, 0.0],
            x: [1.0, 0.0, 0.0],
            loops: vec![vec![l([-15.0, -3.0], [15.0, -3.0]), l([15.0, -3.0], [15.0, 3.0]), l([15.0, 3.0], [-15.0, 3.0]), l([-15.0, 3.0], [-15.0, -3.0])]],
        };
        for d in [1.0, -1.0] {
            let v = volume(&round_tool([0.0; 3], [0.0, 0.0, 1.0], 40.0, 20.0, &p, d).unwrap());
            assert!(v > 170.0 && v < 200.0, "{v}");
        }
    }

    /// Curves and slanted lines stay smooth: a few walls, not a strip for every chord.
    #[test]
    fn a_ring_and_a_kite_round_a_cylinder() {
        let (o, n, x) = ([0.0, -40.0, 8.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let ring = |r: f64| vec![Seg2::Arc { a: [r, 0.0], m: [0.0, r], b: [-r, 0.0] }, Seg2::Arc { a: [-r, 0.0], m: [0.0, -r], b: [r, 0.0] }];
        let kite: Vec<Seg2> = [[5.0, 0.0], [0.0, 5.0], [-5.0, 0.0], [0.0, -5.0], [5.0, 0.0]].windows(2).map(|w| Seg2::Line { a: w[0], b: w[1] }).collect();
        // As wide as drawn at every height, between the two cylinders.
        let layer = |half: &dyn Fn(f64) -> f64, top: f64| {
            let m = 2000;
            let under = |rr: f64, e: f64| e * (rr * rr - e * e).sqrt() + rr * rr * (e / rr).asin();
            (0..m).map(|k| -top + (k as f64 + 0.5) * 2.0 * top / m as f64).map(|z| 12.0 * (half(z) / 12.0).sin()).map(|e| (under(13.0, e) - under(12.0, e)) * 2.0 * top / m as f64).sum::<f64>()
        };
        let disc = |r: f64| layer(&move |z: f64| (r * r - z * z).sqrt(), r);
        for (loops, want, walls) in [(vec![ring(4.0), ring(2.0)], disc(4.0) - disc(2.0), 2), (vec![kite], layer(&|z: f64| 5.0 - z.abs(), 5.0), 4)] {
            let g = round_tool([0.0; 3], [0.0, 0.0, 1.0], 16.0, 12.0, &Profile { o, n, x, loops }, 1.0).unwrap();
            assert!((volume(&g) - want).abs() < 2e-3, "{} {want}", volume(&g));
            // One wall for each curve drawn, between the two round ends.
            assert_eq!(g.faces.len(), walls + 2);
        }
    }
}
