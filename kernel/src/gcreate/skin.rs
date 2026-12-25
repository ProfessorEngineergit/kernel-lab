//! The walls of one step of a motion given by poles: per piece of the outline its poles across,
//! each with its poles along the way. What lies on a plane, cylinder, cone, extrusion or surface of
//! revolution goes there, the rest stays a spline.

use super::build::*;
use super::fit::value;
use super::loft::{along, between, common, straight_rail};
use super::seg::*;
use super::track::{knit, knots, spline, surface};
use crate::geom::*;

/// The wall of one piece: across it u in [0, 1], along the way v in the knots shared by all.
#[derive(Clone, Debug)]
pub(crate) struct Side {
    pub ku: Knots,
    /// Per pole across, the poles along.
    pub rows: Vec<Vec<P3>>,
}

/// The stand-ins of an outline's pieces at a point: they say where it is, and u.
pub(crate) fn tip_pieces(p: P3, n: usize) -> Vec<Piece> { vec![Piece { c: Curve::Line { p, d: [0.0, 0.0, 1.0] }, t0: 0.0, t1: 1.0 }; n] }

/// The outline's pieces at an inner place of the way, given by their poles.
pub(crate) fn stations(sides: &[Side], last: bool) -> Vec<Piece> {
    sides
        .iter()
        .map(|s| {
            let p: Vec<P3> = s.rows.iter().map(|r| r[if last { r.len() - 1 } else { 0 }]).collect();
            let (a, b) = (p[0], p[p.len() - 1]);
            let n = p.len() - 1;
            let deg = s.ku.deg as f64;
            // The means of the inner knots: where a line's poles lie.
            let x = |i: usize| s.ku.k[i + 1..=i + s.ku.deg].iter().sum::<f64>() / deg;
            if dist(a, b) > TOL && (0..=n).all(|i| dist(p[i], madd(a, sub(b, a), x(i))) <= 1e-10) {
                Piece::line(a, b)
            } else {
                Piece { c: spline(s.ku.clone(), p), t0: 0.0, t1: 1.0 }
            }
        })
        .collect()
}

/// A piece the walls between two outlines can be made of directly.
fn simple(p: &Piece) -> bool { p.is_line() || conic_parts(&p.c).is_some() || poles(&p.c).is_some() }

/// The straight lines from a piece to a point; `first` where they start there.
pub(crate) fn pointed(a: &Piece, tip: P3, first: bool) -> R<Wall> {
    let (ra, rb) = (sub(tip, a.a()), sub(tip, a.b()));
    if a.is_line() {
        let n = cross(sub(a.b(), a.a()), ra);
        if !(len(n) > 1e-9 * dot(ra, ra)) {
            return Err("loft: the point lies in line with a side of the outline".into());
        }
        return Ok(plane(a.a(), mul(unit(n), if first { -1.0 } else { 1.0 }), sub(a.b(), a.a())));
    }
    let shut = |v: f64, t0: f64, dt: f64| iso_v(t0, dt, v);
    if let Curve::Circle { ax, r } = &a.c {
        let c = sub(tip, ax.o);
        let h = dot(c, ax.z);
        if len(sub(c, mul(ax.z, h))) <= 1e-9 && h.abs() > 10.0 * TOL {
            let up = h.signum();
            let slant = r.hypot(h);
            let surf = Surface::Cone(*ax, *r, (up * -r).atan2(h.abs()));
            let base = iso_v(0.0, 1.0, 0.0);
            let end = shut(up * slant, a.t0, a.t1 - a.t0);
            let rail = |u: f64| if first { iso_u(u, up * slant, -up) } else { iso_u(u, 0.0, up) };
            return Ok(Wall { surf, pcs: Some(if first { [end, rail(a.t1), base, rail(a.t0)] } else { [base, rail(a.t1), end, rail(a.t0)] }) });
        }
    }
    let (br, deg, s) = common(&[a]);
    let ku = knots(&br, deg, if deg == 7 { 4 } else { 1 });
    let rows = knit(&br, &s[0], &ku).into_iter().map(|p| if first { vec![tip, p] } else { vec![p, tip] }).collect();
    let surf = surface(ku, Knots { deg: 1, k: vec![0.0, 0.0, 1.0, 1.0] }, rows);
    let (va, vt) = if first { (1.0, 0.0) } else { (0.0, 1.0) };
    let (base, end) = (along(a, va), shut(vt, 0.0, 1.0));
    let (x, y) = (iso_u(1.0, 0.0, 1.0 / len(rb)), iso_u(0.0, 0.0, 1.0 / len(ra)));
    Ok(Wall { surf, pcs: Some(if first { [end, x, base, y] } else { [base, x, end, y] }) })
}

/// Straight walls from one outline to the next, or to a point.
pub(crate) fn straight(a: &[Piece], b: &[Piece], tip: [bool; 2]) -> R<(Vec<Rail>, Vec<Option<Wall>>)> {
    let rails = a.iter().zip(b).map(|(a, b)| straight_rail(a.a(), b.a())).collect::<R<_>>()?;
    let walls = a
        .iter()
        .zip(b)
        .map(|(a, b)| if tip[1] { pointed(a, b.a(), false) } else if tip[0] { pointed(b, a.a(), true) } else { between(a, b) }.map(Some))
        .collect::<R<_>>()?;
    Ok((rails, walls))
}

/// Rails and walls between the outlines a and b, which the sides' poles start and end on.
pub(crate) fn step(a: &[Piece], b: &[Piece], tip: [bool; 2], sides: &[Side], kv: &Knots) -> R<(Vec<Rail>, Vec<Option<Wall>>)> {
    if (tip[0] || a.iter().all(simple)) && (tip[1] || b.iter().all(simple)) && all_straight(sides) {
        return straight(a, b, tip);
    }
    let (v0, v1) = kv.domain();
    let rails = sides.iter().map(|s| Rail::Way(Piece { c: spline(kv.clone(), s.rows[0].clone()), t0: v0, t1: v1 })).collect();
    let walls = sides.iter().enumerate().map(|(j, s)| wall(&a[j], &b[j], tip, s, kv).map(Some)).collect::<R<_>>()?;
    Ok((rails, walls))
}

/// Whether every pole goes straight from its first place to its last, all in step.
fn all_straight(sides: &[Side]) -> bool {
    let rows = || sides.iter().flat_map(|s| &s.rows);
    let chord = |r: &Vec<P3>| sub(r[r.len() - 1], r[0]);
    let long = rows().max_by(|a, b| len(chord(a)).total_cmp(&len(chord(b)))).unwrap();
    let c = chord(long);
    if !(len(c) > 10.0 * TOL) {
        return false;
    }
    let f: Vec<f64> = long.iter().map(|p| dot(sub(*p, long[0]), c) / dot(c, c)).collect();
    f.windows(2).all(|w| w[1] >= w[0] - 1e-14) && rows().all(|r| r.iter().zip(&f).all(|(p, f)| dist(*p, madd(r[0], chord(r), *f)) <= 1e-10))
}

fn wall(a: &Piece, b: &Piece, tip: [bool; 2], s: &Side, kv: &Knots) -> R<Wall> {
    let (v0, v1) = kv.domain();
    let rail = |j: usize| spline(kv.clone(), s.rows[j].clone());
    let last = s.rows.len() - 1;
    let size = s.rows.iter().flatten().map(|p| dist(*p, s.rows[0][0])).fold(0.0, f64::max);
    // Arcs about one axis, alike in angle: a spline turned about it.
    if let Some((o, z, turn)) = coaxial(a, b, tip) {
        let same = (0..=6).all(|i| (0..=24).all(|k| {
            let (u, v) = (i as f64 / 6.0, v0 + (v1 - v0) * k as f64 / 24.0);
            let col: Vec<P3> = s.rows.iter().map(|r| value(kv, r, v)).collect();
            dist(value(&s.ku, &col, u), add(o, rotv(sub(col[0], o), z, u * turn))) <= 5e-8
        }));
        if same {
            let at = |p: &Piece, t: bool, v: f64| if t { iso_v(0.0, turn, v) } else { iso_v(-p.t0, 1.0, v) };
            let pcs = [at(a, tip[0], v0), iso_u(turn, 0.0, 1.0), at(b, tip[1], v1), iso_u(0.0, 0.0, 1.0)];
            return Ok(Wall { surf: Surface::Revolution(Box::new(rail(0)), o, z), pcs: Some(pcs) });
        }
    }
    let surf = surface(s.ku.clone(), kv.clone(), s.rows.clone());
    // All poles in a plane: flat, if the lines across nowhere turn back.
    let nm = surf.normal(0.5, 0.5 * (v0 + v1));
    if len(nm) > 0.0 {
        let nm = unit(nm);
        let o = s.rows[0][0];
        if s.rows.iter().flatten().all(|p| dot(sub(*p, o), nm).abs() <= 1e-10 + 1e-13 * size) {
            for i in 0..=8 {
                for k in tip[0] as usize..=16 - tip[1] as usize {
                    if !(dot(surf.normal(i as f64 / 8.0, v0 + (v1 - v0) * k as f64 / 16.0), nm) > 0.0) {
                        return Err("loft: a side folds over itself".into());
                    }
                }
            }
            return Ok(plane(o, nm, sub(s.rows[last][0], o)));
        }
    }
    // A line that only moves: its way pushed along it.
    if a.is_line() && b.is_line() && !tip[0] && !tip[1] {
        let w = sub(s.rows[last][0], s.rows[0][0]);
        let moved = |r: &Vec<P3>| { let d = sub(r[0], s.rows[0][0]); r.iter().zip(&s.rows[0]).all(|(p, q)| dist(sub(*p, *q), d) <= 1e-10) };
        if s.rows.iter().all(moved) {
            let (c, d) = (rail(0), unit(w));
            if (0..=64).all(|k| len(cross(unit(c.d1(v0 + (v1 - v0) * k as f64 / 64.0).1), d)) > 1e-3) {
                let pcs = [iso_u(v0, 0.0, 1.0), iso_v(0.0, 1.0, len(w)), iso_u(v1, 0.0, 1.0), iso_v(0.0, 1.0, 0.0)];
                return Ok(Wall { surf: Surface::Extrusion(Box::new(c), d), pcs: Some(pcs) });
            }
        }
    }
    let at = |p: &Piece, v: f64| along(p, v);
    Ok(Wall { surf, pcs: Some([at(a, v0), iso_u(1.0, 0.0, 1.0), at(b, v1), iso_u(0.0, 0.0, 1.0)]) })
}

/// The common axis of two arcs in parallel planes that start in one direction and turn alike (or
/// of one, and a point on it), and the turn.
fn coaxial(a: &Piece, b: &Piece, tip: [bool; 2]) -> Option<(P3, P3, f64)> {
    let (p, q) = if tip[0] { (b, a) } else { (a, b) };
    let Curve::Circle { ax, .. } = &p.c else { return None };
    let turn = p.t1 - p.t0;
    let on = |c: P3| len(cross(sub(c, ax.o), ax.z)) <= 1e-9;
    if tip[0] || tip[1] {
        return on(q.a()).then_some((ax.o, ax.z, turn));
    }
    let Curve::Circle { ax: y, .. } = &q.c else { return None };
    let aim = |p: &Piece, o: P3| unit(sub(p.a(), o));
    (len(cross(ax.z, y.z)) <= 1e-12 && dot(ax.z, y.z) > 0.0 && on(y.o) && ((q.t1 - q.t0) - turn).abs() <= 1e-10 && dist(aim(p, ax.o), aim(q, y.o)) <= 1e-10)
        .then_some((ax.o, ax.z, turn))
}
