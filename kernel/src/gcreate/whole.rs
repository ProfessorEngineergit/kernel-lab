//! The cubics of a spline as one curve again. A spline is given cubic by cubic, and each would make
//! a wall of its own, with an edge to the next where there is none to see.

use super::seg::*;
use super::track::{knots, spline};
use super::Outline;
use crate::geom::*;

/// How many times longer or shorter one cubic's handle may be than the one it continues.
const UNEVEN: f64 = 50.0;

/// Points of a sketch in space.
pub(super) fn places(ax: &Ax, p: &[P2]) -> Vec<P3> {
    p.iter().map(|p| add(ax.o, add(mul(ax.x, p[0]), mul(ax.y, p[1])))).collect()
}

/// The outline with the pieces joined that meet at one of the points `at` and run on smoothly there.
pub(super) fn joined(mut s: Outline, at: &[P3]) -> Outline {
    if at.is_empty() {
        return s;
    }
    for l in s.shapes.iter_mut().flatten() {
        let mut out: Vec<Piece> = Vec::new();
        let mut run: Vec<[P3; 4]> = Vec::new();
        let mut from = 0;
        for (k, p) in l.iter().enumerate() {
            let q = as_cubic(p);
            let on = match (&q, run.last()) {
                (Some(q), Some(r)) => at.iter().any(|x| dist(*x, q[0]) <= TOL) && runs_on(r, q),
                _ => false,
            };
            if !on {
                close(&l[from..k], &mut run, &mut out);
                from = k;
            }
            run.extend(q);
        }
        close(&l[from..], &mut run, &mut out);
        *l = out;
    }
    s
}

fn as_cubic(p: &Piece) -> Option<[P3; 4]> {
    if p.is_line() {
        let (a, b) = (p.a(), p.b());
        let d = sub(b, a);
        return Some([a, madd(a, d, 1.0 / 3.0), madd(a, d, 2.0 / 3.0), b]);
    }
    poles(&p.c)?.try_into().ok()
}

/// Whether the second cubic leaves in the direction the first arrives in, about as fast.
fn runs_on(a: &[P3; 4], b: &[P3; 4]) -> bool {
    let (u, v) = (sub(a[3], a[2]), sub(b[1], b[0]));
    let (lu, lv) = (len(u), len(v));
    if !(lu > TOL && lv > TOL) || lu > UNEVEN * lv || lv > UNEVEN * lu {
        return false;
    }
    // The joint is where the two handles say it is.
    dist(madd(a[2], sub(b[1], a[2]), lu / (lu + lv)), a[3]) <= 1e-3 * TOL
}

/// Ends the run: one cubic stays the piece it was, several are one spline, whose speed is the same
/// on both sides of every joint.
fn close(pieces: &[Piece], run: &mut Vec<[P3; 4]>, out: &mut Vec<Piece>) {
    let q = std::mem::take(run);
    if pieces.len() < 2 || q.len() != pieces.len() {
        out.extend_from_slice(pieces);
        return;
    }
    if pieces.iter().all(|p| p.is_line()) {
        out.push(Piece::line(q[0][0], q[q.len() - 1][3]));
        return;
    }
    let mut br = vec![0.0, 3.0 * dist(q[0][0], q[0][1])];
    for w in q.windows(2) {
        let n = br.len();
        let h = (br[n - 1] - br[n - 2]) * dist(w[1][0], w[1][1]) / dist(w[0][2], w[0][3]);
        br.push(br[n - 1] + h);
    }
    let mut p = vec![q[0][0]];
    p.extend(q.iter().flat_map(|c| [c[1], c[2]]));
    p.push(q[q.len() - 1][3]);
    let t1 = br[br.len() - 1];
    out.push(Piece { c: spline(knots(&br, 3, 2), p), t0: 0.0, t1 });
}

#[cfg(test)]
mod tests {
    use super::super::{extrude, extrude_whole, revolve, revolve_whole, Profile, Seg2};
    use super::*;

    /// A wave of cubics between two straight sides, as the app draws a spline: unit tangents,
    /// handles a third of the chord.
    fn wave(n: usize) -> (Profile, Vec<P2>) {
        let at = |i: usize| -> P2 { [i as f64 * 2.0, (i as f64 * 0.9).sin() * 1.5] };
        let dir = |a: P2, b: P2| -> P2 {
            let d = [b[0] - a[0], b[1] - a[1]];
            let l = d[0].hypot(d[1]);
            [d[0] / l, d[1] / l]
        };
        let tan = |i: usize| -> P2 {
            if i == 0 {
                return dir(at(0), at(1));
            }
            if i == n {
                return dir(at(n - 1), at(n));
            }
            let (a, b) = (dir(at(i - 1), at(i)), dir(at(i), at(i + 1)));
            dir([0.0, 0.0], [a[0] + b[0], a[1] + b[1]])
        };
        let mut poles = vec![at(0)];
        for i in 0..n {
            let (a, b) = (at(i), at(i + 1));
            let h = (b[0] - a[0]).hypot(b[1] - a[1]) / 3.0;
            let (s, t) = (tan(i), tan(i + 1));
            poles.extend([[a[0] + s[0] * h, a[1] + s[1] * h], [b[0] - t[0] * h, b[1] - t[1] * h], b]);
        }
        let end = at(n);
        let sides = [[end[0], -5.0], [0.0, -5.0]];
        let l = vec![
            Seg2::Spline { poles },
            Seg2::Line { a: end, b: sides[0] },
            Seg2::Line { a: sides[0], b: sides[1] },
            Seg2::Line { a: sides[1], b: at(0) },
        ];
        let p = Profile { o: [1.0, 2.0, 3.0], n: [0.3, 0.1, 0.9], x: [1.0, 0.0, 0.0], loops: vec![l] };
        (p, (1..n).map(at).collect())
    }

    #[test]
    fn a_turned_spline_makes_one_wall() {
        let (p, inner) = wave(9);
        let ax = Ax::new(p.o, p.n, Some(p.x));
        let o = add(p.o, mul(ax.y, -5.0));
        for (turn, ends) in [(std::f64::consts::TAU, 0), (2.0, 2), (-2.0, 2)] {
            let many = revolve(&p, o, ax.x, turn, 0.0).unwrap();
            let one = revolve_whole(&p, o, ax.x, turn, 0.0, &inner).unwrap();
            assert_eq!((many.faces.len(), one.faces.len()), (11 + ends, 3 + ends));
            let (a, b) = (measured(&many), measured(&one));
            assert!((a - b).abs() < 1e-3 * a, "{a} {b}");
        }
    }

    fn measured(g: &crate::gbrep::GBrep) -> f64 {
        let m = crate::tess::tessellate(g, 2e-3, 0.05).unwrap();
        m.idx.chunks(3).map(|t| dot(m.pos[t[0] as usize], cross(m.pos[t[1] as usize], m.pos[t[2] as usize])) / 6.0).sum()
    }

    /// What is done to a part afterwards comes out the same with one wall as with nine.
    #[test]
    fn one_wall_is_worked_on_like_many() {
        use crate::gbool::{boolean, BoolOp};
        use crate::gbrep::GBrep;
        let (mut p, inner) = wave(9);
        (p.o, p.n) = ([0.0; 3], [0.0, 0.0, 1.0]);
        let (many, one) = (extrude(&p, 7.0).unwrap(), extrude_whole(&p, 7.0, &inner).unwrap());
        let on = |g: &GBrep, want: &dyn Fn(P3, P3, bool) -> bool| -> Vec<usize> {
            (0..g.edges.len())
                .filter(|&e| {
                    let (c, a, b) = (g.edges[e].curve.as_ref().unwrap(), g.edges[e].t0, g.edges[e].t1);
                    want(c.at(a), c.at(b), matches!(c, Curve::Nurbs(_)))
                })
                .collect()
        };
        let top = |g: &GBrep| on(g, &|a, b, bent| bent && a[2] > 6.9 && b[2] > 6.9);
        let post = |g: &GBrep| on(g, &|a, b, _| a[0].hypot(a[1]) < 1e-6 && b[0].hypot(b[1]) < 1e-6);
        let lid = |g: &GBrep| (0..g.faces.len()).filter(|&f| matches!(g.faces[f].surf, Surface::Plane(ax) if ax.z[2].abs() > 0.99 && ax.o[2] > 6.9)).collect::<Vec<_>>();
        let pin = |o: P3, z: P3, x: P3, r: f64, h: f64| crate::gprim::cylinder_brep(o, z, x, r, h);
        let across = pin([9.0, -9.0, 3.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], 1.5, 20.0);
        let along = pin([-3.0, 0.3, 3.5], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.1, 30.0);
        type Work<'a> = (&'a str, Box<dyn Fn(&GBrep) -> Result<GBrep, String> + 'a>);
        let works: Vec<Work> = vec![
            ("bore across", Box::new(|g| boolean(g, &across, BoolOp::Cut))),
            ("bore along", Box::new(|g| boolean(g, &along, BoolOp::Cut))),
            ("rod along", Box::new(|g| boolean(g, &along, BoolOp::Fuse))),
            ("round the top", Box::new(|g| crate::gfillet::blend(g, &top(g), 0.4, true))),
            ("bevel the top", Box::new(|g| crate::gfillet::blend(g, &top(g), 0.4, false))),
            ("round a corner", Box::new(|g| crate::gfillet::blend(g, &post(g), 0.4, true))),
            ("shell", Box::new(|g| crate::gshell::shell(g, &lid(g), 0.4))),
        ];
        let mut bad = Vec::new();
        for (what, work) in &works {
            let run = |g: &GBrep| {
                let t = std::time::Instant::now();
                (work(g).map(|r| (measured(&r), r.faces.len())), t.elapsed().as_millis())
            };
            let (a, b) = (run(&many), run(&one));
            println!("{what}: nine {a:?}, one {b:?}");
            match (&a.0, &b.0) {
                (Ok(x), Ok(y)) if (x.0 - y.0).abs() < 1e-3 * x.0 => {}
                (Err(_), Ok(_)) => {}
                _ => bad.push(*what),
            }
        }
        assert!(bad.is_empty(), "{bad:?}");
    }

    #[test]
    fn a_spline_makes_one_wall() {
        let (p, inner) = wave(9);
        let (many, one) = (extrude(&p, 7.0).unwrap(), extrude_whole(&p, 7.0, &inner).unwrap());
        assert_eq!((many.faces.len(), one.faces.len()), (14, 6));
        let v = |g: &crate::gbrep::GBrep| crate::gmass::volume(g).unwrap();
        assert!((v(&many) - v(&one)).abs() < 1e-9 * v(&many), "{} {}", v(&many), v(&one));
        // Down as well, and with one joint left out: two walls.
        assert_eq!(extrude_whole(&p, -7.0, &inner).unwrap().faces.len(), 6);
        assert_eq!(extrude_whole(&p, 7.0, &inner[1..]).unwrap().faces.len(), 7);
    }
}
