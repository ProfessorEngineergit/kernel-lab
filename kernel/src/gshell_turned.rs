//! Shells of turned bodies (cups, vases, bottles, rings): all faces go all the way round one axis. What the
//! body is in a half-plane from that axis says everything, so the hollow is made there: the outline's kept
//! pieces moved in by the wall, arcs round its hollow corners, all of them cut where they cross, and of the
//! parts those kept that are as far from every kept piece as the wall is thick. Together with what is left of
//! the outline they bound the wall, which is turned again.

use crate::gbrep::*;
use crate::gcreate::Outline;
use crate::gcreate::seg::Piece;
use crate::gcreate::turn::{Axis, turned};
use crate::geom::*;
use crate::gshell::n_out;
use std::f64::consts::{PI, TAU};

/// A piece of the outline: the face it stands for.
#[derive(Clone, Debug)]
struct Part {
    p: Piece,
    f: usize,
}

/// The half-plane: a point on the axis, the axis, the direction away from it and the plane's normal, which is
/// the way of the turn. A body lies to the left of its outline.
struct Half {
    o: P3,
    z: P3,
    e: P3,
    w: P3,
    near: f64,
}

impl Half {
    fn r(&self, p: P3) -> f64 { dot(sub(p, self.o), self.e) }
    fn h(&self, p: P3) -> f64 { dot(sub(p, self.o), self.z) }
    fn right(&self, tan: P3) -> P3 { unit(cross(tan, self.w)) }
}

fn say(x: &str) -> Option<()> {
    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
        eprintln!("turned: {x}");
    }
    None
}

/// The shell, where g is a turned body; None where it is none or this way does not get there.
pub(crate) fn shell(g: &GBrep, open: &[usize], t: f64, scale: f64) -> Option<GBrep> {
    if crate::budget::env_on!("BZK_NO_SHELL_TURNED") {
        return None;
    }
    let near = (1e-8 * scale).max(1e-8);
    let (hp, parts) = outline(g, near)?;
    let hollow = cavity(&hp, &parts, open, t)?;
    let r = wall(&hp, &parts, hollow, g, open.is_empty());
    if r.is_none() {
        say("the hollow and the outline do not go together");
    }
    r
}

/// The outline in a half-plane, one piece after the other, from the axis to the axis or closed.
fn outline(g: &GBrep, near: f64) -> Option<(Half, Vec<Part>)> {
    let circle = |e: usize| match &g.edges[e] {
        GEdge { curve: Some(Curve::Circle { ax, r }), v0, v1, t0, t1, .. } if v0 == v1 && ((t1 - t0).abs() - TAU).abs() < 1e-9 => Some((ax.o, ax.z, *r)),
        _ => None,
    };
    let (o, z, _) = (0..g.edges.len()).find_map(circle)?;
    let on = |p: P3| len(cross(sub(p, o), z)) <= near;
    let along = |d: P3| len(cross(d, z)) <= 1e-9;
    let mut half: Option<P3> = None;
    let mut flat = Vec::new();
    let mut found: Vec<(Piece, usize, P3)> = Vec::new();
    for (f, face) in g.faces.iter().enumerate() {
        let coaxial = match &face.surf {
            Surface::Plane(a) => along(a.z),
            Surface::Cyl(a, _) | Surface::Cone(a, ..) | Surface::Torus(a, ..) => along(a.z) && on(a.o),
            Surface::Sphere(a, _) => on(a.o),
            Surface::Revolution(_, p, d) => along(unit(*d)) && on(*p),
            _ => false,
        };
        let all: Vec<usize> = face.wires.iter().flatten().map(|u| u.0).collect();
        // Beside circles about the axis and points on it only the seam.
        let round = |e: usize| g.edges[e].curve.is_none() || circle(e).is_some_and(|(p, d, _)| on(p) && along(d));
        let mut seams: Vec<usize> = all.iter().copied().filter(|&e| !round(e)).collect();
        seams.sort_unstable();
        if !coaxial || !matches!(seams[..], [] | [_, _]) || seams.first() != seams.last() {
            return None;
        }
        if let Surface::Plane(a) = &face.surf {
            let mut rs: Vec<f64> = all.iter().filter_map(|&e| circle(e)).map(|c| c.2).collect();
            if !seams.is_empty() || rs.is_empty() || rs.len() > 2 || rs.len() != all.len() {
                return None;
            }
            rs.push(0.0);
            rs.sort_by(f64::total_cmp);
            let k = rs.len() - 2;
            flat.push((f, dot(sub(a.o, o), z), rs[k], rs[k + 1]));
            continue;
        }
        let ed = &g.edges[*seams.first()?];
        let p = Piece { c: ed.curve.clone()?, t0: ed.t0.min(ed.t1), t1: ed.t0.max(ed.t1) };
        // A line's parameter counts from its start here.
        let p = if p.is_line() { Piece::line(p.a(), p.b()) } else { p };
        let n = n_out(face, p.mid(), None);
        // Into the half-plane of the first one.
        let out = |q: P3| { let w = sub(q, o); sub(w, mul(z, dot(w, z))) };
        let far = [p.a(), p.mid(), p.b()].map(out).into_iter().max_by(|a, b| len(*a).total_cmp(&len(*b)))?;
        if !(len(far) > 10.0 * near) {
            return None;
        }
        let e = *half.get_or_insert(unit(far));
        let ang = dot(cross(unit(far), e), z).atan2(dot(unit(far), e));
        let (p, n) = if ang.abs() < 1e-14 { (p, n) } else {
            let pt = |q: P3| add(o, rotv(sub(q, o), z, ang));
            let dir = |d: P3| rotv(d, z, ang);
            (p.moved(&Motion { pt: &pt, dir: &dir }), dir(n))
        };
        let w = cross(z, e);
        if (0..=8).any(|k| { let q = sub(p.c.at(p.t0 + (p.t1 - p.t0) * k as f64 / 8.0), o); dot(q, w).abs() > near || dot(q, e) < -near }) {
            return None;
        }
        found.push((p, f, n));
    }
    let e = half?;
    let hp = Half { o, z, e, w: cross(z, e), near };
    for (f, h, r0, r1) in flat {
        let at = |r: f64| madd(madd(o, z, h), e, r);
        if !(r1 - r0 > 10.0 * near) {
            return None;
        }
        let p = Piece::line(at(r0), at(r1));
        let n = n_out(&g.faces[f], p.mid(), None);
        found.push((p, f, n));
    }
    // Each with the body to its left.
    let mut left: Vec<Part> = found.into_iter().map(|(p, f, n)| {
        let r = dot(hp.right(p.c.d1(0.5 * (p.t0 + p.t1)).1), n) > 0.0;
        Part { p: if r { p } else { p.rev() }, f }
    }).collect();
    let first = left.iter().position(|x| hp.r(x.p.a()) <= near).unwrap_or(0);
    let mut row = vec![left.swap_remove(first)];
    while !left.is_empty() {
        let end = row.last()?.p.b();
        let k = left.iter().position(|x| dist(x.p.a(), end) <= 20.0 * near)?;
        row.push(left.swap_remove(k));
    }
    let (a, b) = (row[0].p.a(), row.last()?.p.b());
    let closed = dist(a, b) <= 20.0 * near;
    let ends = hp.r(a) <= near && hp.r(b) <= near && hp.h(a) > hp.h(b);
    // Nowhere else on the axis.
    let touch = row.iter().skip(1).any(|x| hp.r(x.p.a()) <= near);
    if closed == ends || touch {
        return None;
    }
    Some((hp, row))
}

/// A piece moved by d to its right: in several parts where it would fold.
fn moved(hp: &Half, p: &Piece, d: f64) -> Option<Vec<Piece>> {
    match &p.c {
        Curve::Line { .. } => {
            let n = mul(hp.right(p.tangents().0), d);
            Some(vec![Piece::line(add(p.a(), n), add(p.b(), n))])
        }
        Curve::Circle { ax, r } => {
            let m = p.mid();
            let out = dot(hp.right(p.c.d1(0.5 * (p.t0 + p.t1)).1), unit(sub(m, ax.o))).signum();
            let q = r + d * out;
            Some(if q > 1e-6 * r { vec![Piece { c: Curve::Circle { ax: *ax, r: q }, t0: p.t0, t1: p.t1 }] } else { vec![] })
        }
        c => {
            // Where the curve bends more than the wall allows nothing of it is left.
            let n = 400;
            let h = (p.t1 - p.t0) / n as f64;
            let turn = |t: f64| {
                let (a, b) = ((t - 0.01 * h).max(p.t0), (t + 0.01 * h).min(p.t1));
                let (q, v) = (madd(c.at(a), hp.right(c.d1(a).1), d), madd(c.at(b), hp.right(c.d1(b).1), d));
                dot(sub(v, q), sub(c.at(b), c.at(a))) / dot(sub(c.at(b), c.at(a)), sub(c.at(b), c.at(a))).max(1e-300) - 5e-3
            };
            let mut cuts = vec![p.t0];
            let ts: Vec<f64> = (0..=n).map(|k| p.t0 + h * k as f64).collect();
            for w in ts.windows(2) {
                let (mut a, mut b) = (w[0], w[1]);
                let s = turn(a) > 0.0;
                if s != (turn(b) > 0.0) {
                    for _ in 0..40 {
                        let m = 0.5 * (a + b);
                        if (turn(m) > 0.0) == s { a = m } else { b = m }
                    }
                    cuts.push(if s { a } else { b });
                }
            }
            cuts.push(p.t1);
            let tol = 0.5 * hp.near;
            let mut out = Vec::new();
            for w in cuts.windows(2).filter(|w| w[1] - w[0] > 1e-6 * (p.t1 - p.t0) && turn(0.5 * (w[0] + w[1])) > 0.0) {
                match crate::gshell_profile::moved(c, hp.w, d, w[0], w[1], tol) {
                    Ok(m) => out.push(Piece { c: m, t0: w[0], t1: w[1] }),
                    Err(e) if e.contains("jump") => {
                        let Curve::Nurbs(nb) = c else { return None };
                        let mut k = vec![w[0]];
                        k.extend(nb.kn.distinct().0.into_iter().filter(|&t| t > w[0] + 1e-6 * h && t < w[1] - 1e-6 * h));
                        k.push(w[1]);
                        for x in k.windows(2) {
                            out.push(Piece { c: crate::gshell_profile::moved(c, hp.w, d, x[0], x[1], tol).ok()?, t0: x[0], t1: x[1] });
                        }
                    }
                    Err(e) => { say(&e); return None; }
                }
            }
            Some(out)
        }
    }
}

/// A line or an arc that goes on by the length l beyond its end.
fn longer(p: &Piece, l: f64) -> Option<Piece> {
    let speed = len(p.c.d1(p.t1).1);
    match &p.c {
        Curve::Line { .. } => Some(Piece { t1: p.t1 + l, ..p.clone() }),
        Curve::Circle { .. } => (p.t1 - p.t0 + l / speed < TAU - 0.5).then(|| Piece { t1: p.t1 + l / speed, ..p.clone() }),
        _ => None,
    }
}

/// A moved spline (cubic, as `moved` makes it) with a straight tail of length l, in one curve.
fn tailed(p: &Piece, l: f64) -> Option<Piece> {
    let Curve::Nurbs(n) = &p.c else { return None };
    let (ks, ms) = n.kn.distinct();
    if n.periodic || n.rational || n.kn.deg != 3 || (p.t1 - ks[ks.len() - 1]).abs() > 1e-9 * (p.t1 - p.t0) {
        return None;
    }
    let (q, v) = p.c.d1(p.t1);
    let h = l / len(v);
    let mut poles: Vec<P3> = (0..n.pw.len() - 1).map(|i| n.pole(i).0).collect();
    poles.extend([1.0, 2.0, 3.0].map(|k| madd(q, v, h * k / 3.0)));
    let mut knots = ks.clone();
    knots.push(p.t1 + h);
    let mut mults = ms.clone();
    *mults.last_mut()? = 2;
    mults.push(4);
    Some(Piece { c: Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &knots, &mults))), t0: p.t0, t1: p.t1 + h })
}

fn chords(p: &Piece) -> usize {
    match &p.c {
        Curve::Line { .. } => 1,
        Curve::Nurbs(n) => (4 * n.kn.distinct().0.len()).clamp(32, 400),
        _ => 32,
    }
}

/// Parameters on both where two pieces cross. Where they only touch nothing is said.
fn crossings(hp: &Half, a: &Piece, b: &Piece) -> Vec<P2> {
    let flat = |p: &Piece| -> Vec<(f64, P2)> {
        let n = chords(p);
        (0..=n).map(|k| { let t = p.t0 + (p.t1 - p.t0) * k as f64 / n as f64; let q = p.c.at(t); (t, [hp.r(q), hp.h(q)]) }).collect()
    };
    let (x, y) = (flat(a), flat(b));
    let mut out: Vec<P2> = Vec::new();
    for u in x.windows(2) {
        for v in y.windows(2) {
            let (p, q) = (u[0].1, v[0].1);
            let (d, e) = ([u[1].1[0] - p[0], u[1].1[1] - p[1]], [v[1].1[0] - q[0], v[1].1[1] - q[1]]);
            let det = d[0] * e[1] - d[1] * e[0];
            let w = [q[0] - p[0], q[1] - p[1]];
            if det.abs() < 1e-14 * (d[0].hypot(d[1]) * e[0].hypot(e[1])) {
                continue;
            }
            let (s, r) = ((w[0] * e[1] - w[1] * e[0]) / det, (w[0] * d[1] - w[1] * d[0]) / det);
            // The chords lie a little beside the curves.
            if !(-0.3..=1.3).contains(&s) || !(-0.3..=1.3).contains(&r) {
                continue;
            }
            let mut t = [u[0].0 + s * (u[1].0 - u[0].0), v[0].0 + r * (v[1].0 - v[0].0)];
            for _ in 0..30 {
                let ((p, dp), (q, dq)) = (a.c.d1(t[0]), b.c.d1(t[1]));
                let g = sub(q, p);
                let (dp, dq, g) = ([hp.r(add(hp.o, dp)), hp.h(add(hp.o, dp))], [hp.r(add(hp.o, dq)), hp.h(add(hp.o, dq))], [hp.r(add(hp.o, g)), hp.h(add(hp.o, g))]);
                let det = dp[0] * dq[1] - dp[1] * dq[0];
                if det.abs() < 1e-9 * dp[0].hypot(dp[1]) * dq[0].hypot(dq[1]) {
                    break;
                }
                let k = [(g[0] * dq[1] - g[1] * dq[0]) / det, (g[0] * dp[1] - g[1] * dp[0]) / det];
                // Not off the pieces by more than a chord.
                t[0] = (t[0] + k[0]).clamp(a.t0 - (u[1].0 - u[0].0), a.t1 + (u[1].0 - u[0].0));
                t[1] = (t[1] + k[1]).clamp(b.t0 - (v[1].0 - v[0].0), b.t1 + (v[1].0 - v[0].0));
            }
            let (ea, eb) = (hp.near / len(a.c.d1(t[0]).1), hp.near / len(b.c.d1(t[1]).1));
            let there = dist(a.c.at(t[0]), b.c.at(t[1])) <= hp.near && t[0] > a.t0 - ea && t[0] < a.t1 + ea && t[1] > b.t0 - eb && t[1] < b.t1 + eb;
            if there && !out.iter().any(|o| (o[0] - t[0]).abs() < 10.0 * ea && (o[1] - t[1]).abs() < 10.0 * eb) {
                out.push(t);
            }
        }
    }
    out
}

/// The distance of q from a kept piece. What lies beyond an end where it goes over smoothly into an opened one
/// is not its own: there the wall ends straight across.
fn away(p: &(Piece, [bool; 2]), q: P3) -> f64 {
    let (p, free) = (&p.0, p.1);
    let past = |end: bool| {
        let (e, d) = if end { (p.b(), p.tangents().1) } else { (p.a(), mul(p.tangents().0, -1.0)) };
        dot(sub(q, e), d) > -1e-9 * dist(q, e) && distance(p, q) > dist(q, e) - 1e-9 * dist(q, e)
    };
    if free[0] && past(false) || free[1] && past(true) { f64::INFINITY } else { distance(p, q) }
}

fn distance(p: &Piece, q: P3) -> f64 {
    let n = if p.is_line() { 1 } else { 24 };
    let at = |k: usize| p.t0 + (p.t1 - p.t0) * k as f64 / n as f64;
    let k = (0..=n).min_by(|&i, &j| dist(p.c.at(at(i)), q).total_cmp(&dist(p.c.at(at(j)), q))).unwrap_or(0);
    let mut t = p.c.project(q, Some(at(k)));
    if let Some(turn) = p.c.period() {
        t += ((0.5 * (p.t0 + p.t1) - t) / turn).round() * turn;
    }
    dist(p.c.at(t.clamp(p.t0, p.t1)), q).min(dist(p.c.at(at(k)), q))
}

/// The hollow's boundary beside the axis: pieces of its own, and what it takes of the opened ones, each with the
/// index of the outline's piece it belongs to. The own ones run as the outline does.
struct Hollow {
    own: Vec<(Piece, Option<usize>)>,
    mouth: Vec<(Piece, usize)>,
    rest: Vec<(Piece, usize)>,
}

fn cavity(hp: &Half, parts: &[Part], open: &[usize], t: f64) -> Option<Hollow> {
    let n = parts.len();
    let round = dist(parts[0].p.a(), parts[n - 1].p.b()) <= 20.0 * hp.near;
    let opened = |i: usize| open.contains(&parts[i].f);
    let next = |i: usize| if i + 1 < n { Some(i + 1) } else if round && n > 1 { Some(0) } else { None };
    let ring: Vec<Piece> = parts.iter().map(|x| x.p.clone()).collect();
    let mut body = ring.clone();
    if !round {
        body.push(Piece::line(ring[n - 1].b(), ring[0].a()));
    }
    // (A finely drawn line will do: what is asked about lies well away from it, or beside a straight piece.)
    let drawn: Vec<P2> = body.iter().flat_map(|p| {
        let n = if p.is_line() { 1 } else { 8 * chords(p) };
        (0..n).map(move |k| p.c.at(p.t0 + (p.t1 - p.t0) * k as f64 / n as f64))
    }).map(|q| [hp.r(q), hp.h(q)]).collect();
    let inside = |p: P3| {
        let (x, y) = (hp.r(p), hp.h(p));
        let m = drawn.len();
        (0..m).filter(|&k| {
            let (a, b) = (drawn[k], drawn[(k + 1) % m]);
            (a[1] > y) != (b[1] > y) && x < a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        }).count() % 2 == 1
    };
    // Kept pieces, longer where a leaning wall would not reach an opened neighbour.
    let mut kept: Vec<(Piece, [bool; 2])> = Vec::new();
    let mut lines: Vec<(Piece, Option<usize>)> = Vec::new();
    for i in (0..n).filter(|&i| !opened(i)) {
        let mut p = ring[i].clone();
        let mut free = [false; 2];
        let mut tails = [0.0; 2];
        let before = (0..n).find(|&k| next(k) == Some(i));
        for (nb, end) in [(before, false), (next(i), true)] {
            let Some(o) = nb.filter(|&k| opened(k)) else { continue };
            let (a, b) = if end { (ring[i].tangents().1, ring[o].tangents().0) } else { (ring[o].tangents().1, ring[i].tangents().0) };
            let (c, s) = (dot(a, b), dot(cross(a, b), hp.w));
            if s.abs() < 1e-6 && c > 0.0 {
                // Smooth: straight across.
                free[end as usize] = true;
                let (q, x) = if end { (ring[i].b(), a) } else { (ring[i].a(), b) };
                let across = Piece::line(q, madd(q, hp.right(x), -t));
                lines.push((if end { across.rev() } else { across }, None));
                continue;
            }
            if s < 1e-2 {
                say("an opened face at the foot of a wall, or nearly level with it");
                return None;
            }
            let l = 1.5 * t * (c / s).max(0.0) + 0.1 * t;
            let bent = !matches!(p.c, Curve::Line { .. } | Curve::Circle { .. });
            let more = if bent {
                // A spline goes on straight.
                tails[end as usize] = l;
                let (q, d) = if end { (p.b(), a) } else { (p.a(), mul(b, -1.0)) };
                Piece::line(q, madd(q, d, l))
            } else {
                let x = if end { longer(&p, l) } else { longer(&p.rev(), l).map(|x| x.rev()) };
                let Some(x) = x else { say("a wall that cannot be made longer"); return None };
                let was = p.t1 - p.t0;
                p = x;
                if end { p.part(p.t0 + was, p.t1) } else { p.part(p.t0, p.t1 - was).rev() }
            };
            if (1..=6).any(|k| inside(more.c.at(more.t0 + (more.t1 - more.t0) * k as f64 / 6.0))) {
                say("a wall that would run back into the body");
                return None;
            }
            if bent {
                kept.push((more, [false; 2]));
            }
        }
        let mut ms = moved(hp, &p, -t)?;
        for end in [false, true] {
            let l = tails[end as usize];
            let m = if end { ms.last_mut() } else { ms.first_mut() };
            if let (true, Some(m)) = (l > 0.0, m) {
                *m = if end { tailed(m, l)? } else { tailed(&m.rev(), l)?.rev() };
            }
        }
        lines.extend(ms.into_iter().map(|m| (m, Some(i))));
        kept.push((p, free));
    }
    // Round the hollow corners, and round a hollow tip on the axis.
    for i in (0..n).filter(|&i| !opened(i)) {
        let mut arcs = Vec::new();
        if let Some(j) = next(i).filter(|&j| !opened(j)) {
            let (a, b) = (ring[i].tangents().1, ring[j].tangents().0);
            if dot(cross(a, b), hp.w) < -1e-9 {
                arcs.push((ring[i].b(), mul(hp.right(a), -1.0), mul(hp.right(b), -1.0)));
            } else if dot(a, b) < -1.0 + 1e-6 {
                return None;
            }
        }
        if !round && i == 0 && dot(hp.right(ring[0].tangents().0), hp.e) < -1e-9 {
            arcs.push((ring[0].a(), mul(hp.z, -1.0), mul(hp.right(ring[0].tangents().0), -1.0)));
        }
        if !round && i == n - 1 && dot(hp.right(ring[i].tangents().1), hp.e) < -1e-9 {
            arcs.push((ring[i].b(), mul(hp.right(ring[i].tangents().1), -1.0), hp.z));
        }
        for (o, a, b) in arcs {
            // It turns the other way than the body's own corners.
            let ax = Ax { o, z: mul(hp.w, -1.0), x: a, y: cross(mul(hp.w, -1.0), a) };
            let s = dot(b, ax.y).atan2(dot(b, ax.x));
            if s > 0.0 && s < PI {
                lines.push((Piece { c: Curve::Circle { ax, r: t }, t0: 0.0, t1: s }, None));
            }
        }
    }
    // Cut where they cross each other, an opened piece or the axis.
    let mouths: Vec<usize> = (0..n).filter(|&i| opened(i)).collect();
    let all: Vec<Piece> = lines.iter().map(|x| x.0.clone()).chain(mouths.iter().map(|&i| ring[i].clone())).collect();
    let (lo, hi) = all.iter().chain(&ring).flat_map(|p| [p.a(), p.b(), p.mid()]).map(|p| hp.h(p)).fold((f64::INFINITY, f64::NEG_INFINITY), |a, h| (a.0.min(h), a.1.max(h)));
    let pole = Piece::line(madd(hp.o, hp.z, lo - 1.0 - 10.0 * t), madd(hp.o, hp.z, hi + 1.0 + 10.0 * t));
    let mut at: Vec<Vec<f64>> = all.iter().map(|p| vec![p.t0, p.t1]).collect();
    for i in 0..all.len() {
        at[i].extend(crossings(hp, &all[i], &pole).iter().map(|x| x[0]));
        for j in i + 1..all.len() {
            for x in crossings(hp, &all[i], &all[j]) {
                at[i].push(x[0]);
                at[j].push(x[1]);
            }
        }
    }
    let far = |q: P3| kept.iter().all(|k| away(k, q) >= t - 5.0 * hp.near);
    let mut out = Hollow { own: vec![], mouth: vec![], rest: vec![] };
    for (i, p) in all.iter().enumerate() {
        let eps = hp.near / len(p.c.d1(0.5 * (p.t0 + p.t1)).1);
        let ts = &mut at[i];
        ts.iter_mut().for_each(|x| *x = x.clamp(p.t0, p.t1));
        ts.sort_by(f64::total_cmp);
        ts.dedup_by(|a, b| *a - *b < 10.0 * eps);
        // (The end itself stays, not what lies next to it.)
        if let Some(l) = ts.last_mut() { *l = p.t1 }
        for w in ts.windows(2) {
            let q = p.part(w[0], w[1]);
            let ms = [0.5, 0.2, 0.8].map(|s| q.c.at(q.t0 + s * (q.t1 - q.t0)));
            let good = ms.map(|m| hp.r(m) > 0.0 && far(m));
            let own = i < lines.len();
            if good[0] != good[1] || good[0] != good[2] {
                say("a piece that is partly far enough");
                return None;
            }
            if !own {
                let k = mouths[i - lines.len()];
                if good[0] { out.mouth.push((q, k)) } else { out.rest.push((q, k)) }
            } else if good[0] && inside(ms[0]) {
                out.own.push((q, lines[i].1));
            }
        }
    }
    if out.own.is_empty() || !mouths.iter().all(|m| out.mouth.iter().any(|x| x.1 == *m)) {
        say("nothing is left, or not up to an opened face");
        return None;
    }
    Some(out)
}

/// The wall itself: the outline without the hollow's mouths, and the hollow's own pieces turned round.
fn wall(hp: &Half, parts: &[Part], hollow: Hollow, g: &GBrep, shut: bool) -> Option<GBrep> {
    let gone: Vec<usize> = hollow.mouth.iter().map(|x| x.1).collect();
    let near = 100.0 * hp.near;
    // Every piece of the hollow hangs together with its mouths, or there are none.
    let mut left: Vec<Part> = parts.iter().enumerate().filter(|(i, _)| !gone.contains(i)).map(|x| x.1.clone()).collect();
    left.extend(hollow.rest.iter().filter(|x| gone.contains(&x.1)).map(|(p, i)| Part { p: p.clone(), f: parts[*i].f }));
    let inner = usize::MAX;
    left.extend(hollow.own.iter().map(|(p, _)| Part { p: p.rev(), f: inner }));
    // On the axis the wall goes from every second end to the next.
    let mut ends: Vec<P3> = left.iter().flat_map(|x| [x.p.a(), x.p.b()]).filter(|&p| hp.r(p) <= 10.0 * hp.near).collect();
    ends.sort_by(|a, b| hp.h(*a).total_cmp(&hp.h(*b)));
    if ends.len() % 2 != 0 {
        return None;
    }
    for w in ends.chunks(2) {
        if dist(w[0], w[1]) <= near {
            return None;
        }
        // (The outline comes down beside it.)
        left.push(Part { p: Piece::line(w[0], w[1]), f: usize::MAX - 1 });
    }
    let mut loops: Vec<Vec<Part>> = Vec::new();
    while let Some(first) = left.pop() {
        let mut l = vec![first];
        while dist(l.last()?.p.b(), l[0].p.a()) > near {
            let end = l.last()?.p.b();
            let mut c = (0..left.len()).filter(|&k| dist(left[k].p.a(), end) <= near);
            let (k, more) = (c.next()?, c.next());
            if more.is_some() {
                return None;
            }
            l.push(left.swap_remove(k));
        }
        loops.push(l);
    }
    let area = |l: &[Part]| l.iter().map(|x| x.p.integral(&|p, d| { let q = sub(p, hp.o); 0.5 * dot(cross(q, d), hp.w) })).sum::<f64>();
    let (outer, holes): (Vec<_>, Vec<_>) = loops.into_iter().partition(|l| area(l) > 0.0);
    // One body; a hollow within it only where nothing is opened.
    if outer.len() != 1 || !shut && !holes.is_empty() || holes.iter().any(|l| l.iter().any(|x| x.f != inner)) {
        say("not one wall");
        return None;
    }
    let row: Vec<Vec<Part>> = outer.into_iter().chain(holes).collect();
    let ax = Axis { o: hp.o, z: hp.z };
    let shapes = vec![row.iter().map(|l| l.iter().map(|x| x.p.clone()).collect()).collect()];
    let mut r = turned(&Outline { ax: Ax { o: hp.o, z: hp.w, x: hp.e, y: cross(hp.w, hp.e) }, shapes }, &ax, TAU).map_err(|e| say(&e)).ok()?;
    let volume = |r: &GBrep| (0..r.faces.len()).map(|f| crate::gcreate::check::flux(r, f, hp.o)).sum::<f64>() / 3.0;
    // (Walls of other kinds stay as they were made and checked.)
    let arcs = r.faces.iter().any(|f| matches!(&f.surf, Surface::Revolution(c, ..) if matches!(**c, Curve::Circle { .. })));
    let before = if arcs { volume(&r) } else { 0.0 };
    r.faces.iter_mut().enumerate().for_each(|(f, face)| {
        // A wall round a corner nearer to the axis than it is thick: still a torus (one that meets itself, but
        // not here), as every other round of a hollow.
        let Surface::Revolution(c, ..) = &face.surf else { return };
        let Curve::Circle { ax: c, r: small } = &**c else { return };
        let big = hp.r(c.o);
        if big <= 1e-6 * small || dot(c.z, hp.w).abs() < 1.0 - 1e-12 {
            return;
        }
        let e = unit(sub(sub(c.o, hp.o), mul(hp.z, hp.h(c.o))));
        let torus = Surface::Torus(Ax { o: madd(hp.o, hp.z, hp.h(c.o)), z: hp.z, x: e, y: cross(hp.z, e) }, big, *small);
        // The angle in the tube of the circle's own zero, and its sense.
        let (phi, way) = (dot(c.x, hp.z).atan2(dot(c.x, e)), if dot(cross(c.z, e), hp.z) > 0.0 { 1.0 } else { -1.0 });
        let mut to = Vec::new();
        for (k, ed) in r.edges.iter().enumerate() {
            for (n, (_, a, b)) in ed.pcs.iter().enumerate().filter(|x| x.1.0 == f) {
                let turn = |p: &PCurve| match p {
                    PCurve::Line { o, d } => Some(PCurve::Line { o: [o[0], phi + way * o[1]], d: [d[0], way * d[1]] }),
                    _ => None,
                };
                let Some(a) = turn(a) else { return };
                let b = match b { Some(b) => { let Some(b) = turn(b) else { return }; Some(b) } None => None };
                to.push((k, n, a, b));
            }
        }
        // It has to be the same place, and to look the same way.
        let at = |k: usize, p: &PCurve| { let ed = &r.edges[k]; let t = 0.5 * (ed.t0 + ed.t1); (p.at(t), t) };
        let same = to.iter().all(|(k, n, a, _)| {
            let (q, t) = at(*k, a);
            let was = r.edges[*k].pcs[*n].1.at(t);
            dist(torus.at(q[0], q[1]), face.surf.at(was[0], was[1])) <= 1e-9 * small && dot(torus.normal(q[0], q[1]), face.surf.normal(was[0], was[1])).abs() > 0.5
        });
        if !same || to.is_empty() {
            return;
        }
        let (k, n, a, _) = &to[0];
        let (q, t) = at(*k, a);
        let was = r.edges[*k].pcs[*n].1.at(t);
        let flip = dot(torus.normal(q[0], q[1]), face.surf.normal(was[0], was[1])) < 0.0;
        for (k, n, a, b) in to {
            let x = &mut r.edges[k].pcs[n];
            // Seen from the other side the boundary runs the other way, and a seam's two places change.
            (x.1, x.2) = match b { Some(b) if flip => (b, Some(a)), b => (a, b) };
        }
        face.surf = torus;
        if flip {
            face.rev = !face.rev;
            for w in &mut face.wires {
                w.reverse();
                w.iter_mut().for_each(|u| u.1 = !u.1);
            }
        }
    });
    // Which face came from which.
    for f in r.faces.iter_mut() {
        let hit = row.iter().flatten().filter(|x| x.f < usize::MAX - 1).filter(|x| {
            [0.1, 0.5, 0.9].iter().all(|s| { let q = x.p.c.at(x.p.t0 + s * (x.p.t1 - x.p.t0)); let uv = f.surf.invert(q, None); dist(f.surf.at(uv[0], uv[1]), q) <= near })
        });
        let old: Vec<usize> = hit.map(|x| x.f).collect();
        f.tag = 0;
        // (Two parts of one level lie in one surface; then the bounds say which.)
        if let Some(&k) = old.first() {
            f.tag = g.faces[k].tag;
        }
    }
    apart(&mut r);
    let v = if arcs { volume(&r) } else { 0.0 };
    if !((v - before).abs() <= 1e-9 * before.abs()) {
        say(&format!("the volume is {v} for {before}"));
        return None;
    }
    if !shut {
        crate::gshell_check::sound(&r, g).map_err(|e| say(&e)).ok()?;
    }
    Some(r)
}

/// Shells of one solid that do not hang together as shells of their own, the largest first.
fn apart(g: &mut GBrep) {
    if g.shells.len() != 1 {
        return;
    }
    let mut of = vec![usize::MAX; g.edges.len()];
    let mut root: Vec<usize> = (0..g.faces.len()).collect();
    fn top(r: &mut [usize], mut k: usize) -> usize {
        while r[k] != k { r[k] = r[r[k]]; k = r[k]; }
        k
    }
    for (f, face) in g.faces.iter().enumerate() {
        for u in face.wires.iter().flatten() {
            if of[u.0] == usize::MAX { of[u.0] = f } else {
                let (a, b) = (top(&mut root, of[u.0]), top(&mut root, f));
                root[a] = b;
            }
        }
    }
    let mut sets: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for f in 0..g.faces.len() {
        sets.entry(top(&mut root, f)).or_default().push(f);
    }
    if sets.len() < 2 {
        return;
    }
    let o = g.verts[0].p;
    let mut all: Vec<(f64, Vec<usize>)> = sets.into_values().map(|s| (s.iter().map(|&f| crate::gcreate::check::flux(g, f, o)).sum(), s)).collect();
    all.sort_by(|a, b| b.0.total_cmp(&a.0));
    g.solids = vec![(0..all.len()).collect()];
    g.shells = all.into_iter().map(|x| x.1).collect();
}
