//! Blends larger than a face beside their edge, where one section holds all along it.
//!
//! The section is a corner between two straight lines, the ball's circle touches both. Where one of
//! the faces ends before the contact, what comes behind its far edge decides:
//!
//! - it goes on smoothly: the ball touches the face behind;
//! - it turns away as the blended edge does (the lower side of a thin plate): nothing is there that
//!   the blend could touch or miss; it stays tangent to the face as if that went on, and the face
//!   behind ends where the two meet;
//! - it turns the other way (a ledge narrower than the ball, a step lower than it): the ball rolls on
//!   that edge, which stays where it is.

use super::*;

/// A face's section, with the way out of the solid at the point where the walk enters it.
enum Sect {
    Line,
    Arc { m: P2, r: f64 },
}

/// An edge that is one point of the section all along.
struct Across {
    q: P2,
    /// How long it is (an angle where the section turns).
    long: f64,
    /// A point of it.
    p: P3,
    edges: Vec<usize>,
}

/// A piece with its section fitted to the faces that are there.
pub(super) struct Fit {
    pub(super) piece: Piece,
    pub(super) wide: Wide,
    pub(super) faces: Vec<usize>,
    pub(super) reach: f64,
}

const NEAR: f64 = 1e-6;

fn s2(a: P2, b: P2) -> P2 { [a[0] - b[0], a[1] - b[1]] }
fn at2(a: P2, d: P2, t: f64) -> P2 { [a[0] + d[0] * t, a[1] + d[1] * t] }
fn dot2(a: P2, b: P2) -> f64 { a[0] * b[0] + a[1] * b[1] }
fn cr2(a: P2, b: P2) -> f64 { a[0] * b[1] - a[1] * b[0] }
fn len2(a: P2) -> f64 { a[0].hypot(a[1]) }
fn unit2(a: P2) -> P2 { let l = len2(a); [a[0] / l, a[1] / l] }

/// The section's plane, all along the piece.
struct Plane<'a>(&'a Piece);

impl Plane<'_> {
    fn point(&self, p: P3) -> P2 {
        match self.0 {
            Piece::Bar { profile, .. } => { let d = sub(p, profile.o); [dot(d, profile.x), dot(d, cross(profile.n, profile.x))] }
            Piece::Turn { ax, .. } => { let q = ax.local(p); [q[0].hypot(q[1]), q[2]] }
            Piece::Changing(_) => [f64::NAN; 2],
        }
    }
    /// A direction at the point p.
    fn way(&self, p: P3, n: P3) -> P2 {
        match self.0 {
            Piece::Bar { profile, .. } => [dot(n, profile.x), dot(n, cross(profile.n, profile.x))],
            Piece::Turn { ax, .. } => { let q = ax.local(p); let x = unit(add(mul(ax.x, q[0]), mul(ax.y, q[1]))); [dot(n, x), dot(n, ax.z)] }
            Piece::Changing(_) => [f64::NAN; 2],
        }
    }
    fn sect(&self, s: &Surface) -> Option<Sect> {
        let on_axis = |ax: &Ax, p: P3| { let q = ax.local(p); q[0].hypot(q[1]) < 1e-7 };
        match (self.0, s) {
            (Piece::Bar { along, .. }, Surface::Plane(a)) => (dot(a.z, *along).abs() < 1e-9).then_some(Sect::Line),
            (Piece::Bar { along, .. }, Surface::Cyl(a, r)) => (len(cross(a.z, *along)) < 1e-9).then(|| Sect::Arc { m: self.point(a.o), r: *r }),
            (Piece::Turn { ax, .. }, Surface::Plane(a)) => (len(cross(a.z, ax.z)) < 1e-9).then_some(Sect::Line),
            (Piece::Turn { ax, .. }, Surface::Cyl(a, _) | Surface::Cone(a, ..)) => (len(cross(a.z, ax.z)) < 1e-9 && on_axis(ax, a.o)).then_some(Sect::Line),
            (Piece::Turn { ax, .. }, Surface::Sphere(a, r)) => on_axis(ax, a.o).then(|| Sect::Arc { m: [0.0, ax.local(a.o)[2]], r: *r }),
            (Piece::Turn { ax, .. }, Surface::Torus(a, major, r)) => (len(cross(a.z, ax.z)) < 1e-9 && on_axis(ax, a.o) && major > r).then(|| Sect::Arc { m: [*major, ax.local(a.o)[2]], r: *r }),
            _ => None,
        }
    }
    /// The edge as a point of the section.
    fn across(&self, g: &GBrep, e: usize) -> Option<(P2, f64, P3)> {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref()?;
        let long = match (self.0, c) {
            (Piece::Bar { .. }, Curve::Line { d, .. }) => (ed.t1 - ed.t0).abs() * len(*d),
            (Piece::Turn { .. }, Curve::Circle { .. }) => (ed.t1 - ed.t0).abs(),
            _ => return None,
        };
        let q = self.point(c.at(ed.t0));
        let one = (1..=8).all(|k| len2(s2(self.point(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0)), q)) < NEAR);
        one.then(|| (q, long, c.at(ed.t0)))
    }
    /// The points of a face's section where it ends, those at `from` left out.
    fn ends(&self, g: &GBrep, f: usize, from: P2, long: f64) -> Vec<Across> {
        let mut all: Vec<Across> = Vec::new();
        for &(e, _) in g.faces[f].wires.iter().flatten() {
            let Some((q, l, p)) = self.across(g, e) else { continue };
            if len2(s2(q, from)) < NEAR || all.iter().any(|a| a.edges.contains(&e)) {
                continue;
            }
            match all.iter_mut().find(|a| len2(s2(a.q, q)) < NEAR) {
                Some(a) => { a.long += l; a.edges.push(e) }
                None => all.push(Across { q, long: l, p, edges: vec![e] }),
            }
        }
        all.retain(|a| a.long > long - 1e-6);
        all
    }
}

/// The face on the other side of an edge.
fn behind(g: &GBrep, e: usize, f: usize) -> Option<usize> {
    g.faces.iter().position(|x| !std::ptr::eq(x, &g.faces[f]) && x.wires.iter().flatten().any(|u| u.0 == e))
}

/// Where the circle of radius r that touches the line c + s d (on the side of n) has its centre at
/// the distance `to` from m: the values of s.
fn centres(c: P2, d: P2, n: P2, r: f64, m: P2, to: f64) -> Vec<f64> {
    let o = s2(at2(c, n, r), m);
    let (b, q) = (dot2(o, d), dot2(o, o) - to * to);
    let w = b * b - q;
    if w < 0.0 || to <= 0.0 { Vec::new() } else { vec![-b + w.sqrt(), -b - w.sqrt()] }
}

/// What the walk over the faces of one side comes to.
struct Contact {
    /// Along the other side's line, from the edge.
    s: f64,
    /// From the contact back to the edge.
    path: Vec<Seg2>,
    /// It lies beyond the solid's faces.
    out: bool,
}

/// The piece at the edge e with a section that suits faces narrower than the blend, or None where it
/// needs none.
pub(super) fn fitted(g: &GBrep, e: usize, piece: &Piece, inner: bool, size: f64, fillet: bool) -> R<Option<Fit>> {
    let (Piece::Bar { profile, .. } | Piece::Turn { profile, .. }) = piece else { return Ok(None) };
    let [Seg2::Line { a, b } | Seg2::Arc { a, b, .. }, Seg2::Line { b: c, .. }, Seg2::Line { .. }] = profile.loops[0].as_slice() else { return Ok(None) };
    let (plane, c, p) = (Plane(piece), *c, [*a, *b]);
    let Some((_, long, at)) = plane.across(g, e) else { return Ok(None) };
    let mut fs: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
    if fs.len() != 2 || fs.iter().any(|&f| !matches!(plane.sect(&g.faces[f].surf), Some(Sect::Line))) {
        return Ok(None);
    }
    let normal = |f: usize, p: P3| crate::gfillet_chain::out_n(g, f, p).map(|n| plane.way(p, n)).filter(|n| (len2(*n) - 1.0).abs() < 1e-6);
    let Some(n0) = normal(fs[0], at) else { return Ok(None) };
    let d = p.map(|p| unit2(s2(p, c)));
    if dot2(n0, d[0]).abs() > dot2(n0, d[1]).abs() {
        fs.swap(0, 1);
    }
    let l = p.map(|p| len2(s2(p, c)));
    // The far ends of the two faces.
    let far = [0, 1].map(|i| {
        plane.ends(g, fs[i], c, long).into_iter()
            .filter(|x| cr2(s2(x.q, c), d[i]).abs() < NEAR && dot2(s2(x.q, c), d[i]) > 0.0)
            .min_by(|x, y| len2(s2(x.q, c)).total_cmp(&len2(s2(y.q, c))))
    });
    let width = [0, 1].map(|i| far[i].as_ref().map_or(f64::INFINITY, |x| len2(s2(x.q, c))));
    let narrow = [0, 1].map(|i| width[i] < l[i] - NEAR);
    if narrow == [false; 2] {
        return Ok(None);
    }
    let away = |x: &Across| x.edges.iter().all(|&e| crate::gfillet::inner_edge(g, e) == Some(inner));
    let smooth = |x: &Across| x.edges.iter().all(|&e| crate::gfillet::smooth_edge(g, e));
    let (mut faces, mut edges) = (fs.clone(), Vec::new());
    for x in far.iter().flatten() {
        edges.extend(&x.edges);
    }
    // The side whose far edge is more than an end.
    let special: Vec<usize> = (0..2).filter(|&i| narrow[i] && !far[i].as_ref().is_some_and(away)).collect();
    let straight = |i: usize, s: f64| vec![Seg2::Line { a: at2(c, d[i], s), b: c }];
    let (s, path, out, mid) = match special[..] {
        [] => (l, [straight(0, l[0]), straight(1, l[1])], narrow, None),
        [i] if fillet => {
            let j = 1 - i;
            let nj = { let x = dot2(d[i], d[j]); unit2(at2(d[i], d[j], -x)) };
            let first = far[i].as_ref().unwrap();
            let w = walk(g, &plane, (c, d[j], nj, size), (first, d[i], fs[i]), inner, long, &normal, (&away, &smooth), (&mut faces, &mut edges))?;
            if !(w.s > 0.0) {
                return Err("a ball that does not reach the other face".into());
            }
            let beyond = w.s > width[j] + NEAR;
            if beyond && !far[j].as_ref().is_some_and(away) {
                return Err("both faces are narrower than the blend".into());
            }
            let m = at2(at2(c, d[j], w.s), nj, size);
            let (Seg2::Line { a: q, .. } | Seg2::Arc { a: q, .. }) = &w.path[0] else { unreachable!() };
            let (mut s, mut out) = ([0.0; 2], [false; 2]);
            (s[j], s[i], out[j], out[i]) = (w.s, len2(s2(*q, c)), beyond, w.out);
            let x = unit2(at2(s2(at2(c, d[j], w.s), m), s2(*q, m), 1.0));
            let mut path = [straight(j, w.s), w.path];
            if i == 0 {
                path.swap(0, 1);
            }
            (s, path, out, Some(at2(m, x, size)))
        }
        [_] => return Err("a chamfer wider than a face".into()),
        // Between two edges: the ball rolls on both.
        _ if fillet && !far.iter().flatten().any(smooth) => {
            let (q, r) = (far[0].as_ref().unwrap().q, far[1].as_ref().unwrap().q);
            let h = s2(r, q);
            let up = unit2([-h[1], h[0]]);
            let up = if dot2(s2(q, c), up) < 0.0 { [-up[0], -up[1]] } else { up };
            let to = (size * size - 0.25 * dot2(h, h)).sqrt();
            let m = at2(at2(q, h, 0.5), up, to);
            // Its middle stands beyond both faces, or it would go into one of them.
            if !(0..2).all(|i| dot2(s2(m, c), d[i]) > width[i]) {
                return Err("a ball that rolls on no two edges".into());
            }
            (width, [straight(0, width[0]), straight(1, width[1])], [false; 2], Some(at2(m, up, -size)))
        }
        _ => return Err("both faces are narrower than the blend".into()),
    };
    let [first, second] = path;
    let start = |x: &[Seg2]| match &x[0] { Seg2::Line { a, .. } | Seg2::Arc { a, .. } => *a, _ => c };
    let (a, b) = (start(&first), start(&second));
    if matches!(piece, Piece::Turn { .. }) && [a, b].iter().any(|q| q[0] < 1e-6 * size) {
        return Err("the ring reaches its axis".into());
    }
    let mut sides = profile.loops[0][..1].to_vec();
    if let Some(m) = mid {
        sides = vec![Seg2::Arc { a, m, b }];
    }
    sides.extend(second);
    sides.extend(first.iter().rev().map(back));
    let mut piece = piece.clone();
    if let Piece::Bar { profile, .. } | Piece::Turn { profile, .. } = &mut piece {
        profile.loops = vec![sides];
    }
    note(|| format!("a face narrower than the blend: widths {width:?} for {l:?}, contacts at {s:?}, beyond {out:?}"));
    Ok(Some(Fit { piece, wide: Wide { fitted: true, out, far: edges, size: 0.0 }, faces, reach: s[0].max(s[1]) }))
}

/// From the far edge `first` of a face onwards: along line (corner c, direction d, side n) the ball
/// of radius r rolls, until it touches one of the faces behind that edge, or an edge.
#[allow(clippy::type_complexity, clippy::too_many_arguments)]
fn walk(g: &GBrep, plane: &Plane, (c, d, n, r): (P2, P2, P2, f64), (first, dir, f): (&Across, P2, usize), inner: bool, long: f64, normal: &dyn Fn(usize, P3) -> Option<P2>, (away, smooth): (&dyn Fn(&Across) -> bool, &dyn Fn(&Across) -> bool), (faces, edges): (&mut Vec<usize>, &mut Vec<usize>)) -> R<Contact> {
    // The ball lies outside at a concave edge.
    let side = if inner { 1.0 } else { -1.0 };
    // From the edge outwards, turned round at the end.
    let mut path: Vec<Seg2> = vec![Seg2::Line { a: c, b: first.q }];
    let done = |mut path: Vec<Seg2>, last: Option<Seg2>, s: f64, out: bool| {
        path.extend(last);
        Ok(Contact { s, path: path.iter().rev().map(back).collect(), out })
    };
    let (mut b, mut p, mut es, mut t, mut f) = (first.q, first.p, first.edges.clone(), dir, f);
    for _ in 0..6 {
        let here = Across { q: b, long, p, edges: es.clone() };
        let next = behind(g, es[0], f).ok_or("an edge of one face")?;
        if !smooth(&here) {
            // The ball rolls on this edge.
            let s = centres(c, d, n, r, b, r).into_iter().fold(f64::NEG_INFINITY, f64::max);
            let m = at2(at2(c, d, s), n, r);
            let (Some(n0), Some(n1)) = (normal(f, p), normal(next, p)) else { return Err("no normal".into()) };
            if !s.is_finite() || side * dot2(s2(m, b), n0) < -NEAR || side * dot2(s2(m, b), n1) < -NEAR {
                return Err("a ball that rolls on no edge".into());
            }
            return done(path, None, s, false);
        }
        f = next;
        if faces.contains(&f) {
            return Err("faces that go round".into());
        }
        faces.push(f);
        let out = normal(f, p).ok_or("no normal")?;
        let ends = plane.ends(g, f, b, long);
        for x in &ends {
            edges.extend(&x.edges);
        }
        // How far along the section a point lies, from b on; the contacts; the way at a point.
        let sect = plane.sect(&g.faces[f].surf).ok_or("a face without one section")?;
        type Along<'a> = Box<dyn Fn(P2) -> f64 + 'a>;
        let (along, touch, turn): (Along, Vec<(f64, P2)>, f64) = match &sect {
            Sect::Line => {
                let k = dot2(d, out);
                let s = (side * r - dot2(s2(at2(c, n, r), b), out)) / k;
                let q = at2(at2(at2(c, d, s), n, r), out, -side * r);
                (Box::new(move |q| dot2(s2(q, b), t)), if k.abs() > 1e-9 { vec![(s, q)] } else { Vec::new() }, 0.0)
            }
            Sect::Arc { m, r: rho } => {
                let (m, rho) = (*m, *rho);
                let x = s2(b, m);
                let turn = cr2(x, t).signum();
                let full = dot2(out, x).signum();
                let touch = centres(c, d, n, r, m, rho + side * full * r).into_iter().map(|s| (s, at2(m, unit2(s2(at2(at2(c, d, s), n, r), m)), rho))).collect();
                (Box::new(move |q| (turn * cr2(x, s2(q, m))).atan2(dot2(x, s2(q, m))).rem_euclid(std::f64::consts::TAU)), touch, turn)
            }
        };
        let end = ends.iter().filter(|x| along(x.q) > 0.0).min_by(|x, y| along(x.q).total_cmp(&along(y.q)));
        let far = end.map_or(f64::INFINITY, |x| along(x.q));
        // A piece of the section from b to q.
        let to = |q: P2| match &sect {
            Sect::Line => Seg2::Line { a: b, b: q },
            Sect::Arc { m, r } => {
                let (s, k) = (0.5 * turn * along(q)).sin_cos();
                let x = unit2(s2(b, *m));
                Seg2::Arc { a: b, m: at2(*m, [x[0] * k - x[1] * s, x[0] * s + x[1] * k], *r), b: q }
            }
        };
        let best = |lim: f64| touch.iter().filter(|x| x.0 > 0.0 && along(x.1) > 0.0 && along(x.1) <= lim).max_by(|x, y| x.0.total_cmp(&y.0));
        if let Some(&(s, q)) = best(far) {
            return done(path, Some(to(q)), s, false);
        }
        let end = end.ok_or("a face without an end")?;
        if away(end) {
            // Beyond the end, as if the face went on.
            let &(s, q) = best(if turn == 0.0 { f64::INFINITY } else { std::f64::consts::PI }).ok_or("no ball touches the faces behind a narrow one")?;
            return done(path, Some(to(q)), s, true);
        }
        path.push(to(end.q));
        if let Sect::Arc { m, .. } = &sect {
            let x = unit2(s2(end.q, *m));
            t = [-turn * x[1], turn * x[0]];
        }
        (b, p, es) = (end.q, end.p, end.edges.clone());
    }
    Err("a long way to a contact".into())
}
