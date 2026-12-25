//! A solid through several outlines. Their pieces are matched one to one first: the corners of the
//! outline with the most of them set the count, the others get theirs where they belong, and the
//! walls between matching pieces follow. Ruled, or through two outlines: straight lines from piece
//! to piece, on a plane, cylinder, cone or extrusion where they lie on one. Smooth, through three
//! or more: one polynomial in the direction of the loft through up to nine outlines, a cubic spline
//! through more; one wall per piece.

use super::build::*;
use super::check::{finish, Expect, OFF};
use super::seg::*;
use super::path::tilt;
use super::sweep::push_wall;
use super::track::{knit, knots, needs, spans, spline, surface};
use super::{Outline, Profile};
use crate::gbrep::GBrep;
use crate::geom::*;
use std::f64::consts::TAU;

/// An outline as the loft sees it: its frame facing the way the loft goes, and its middle.
pub(crate) struct Section {
    pub ax: Ax,
    pub c: P3,
    /// Mean distance of the outline from its middle, for comparing shapes of different size.
    pub r: f64,
    pub l: Vec<Piece>,
}

/// The solid through the outlines, in order.
pub fn loft(profiles: &[Profile], ruled: bool) -> Result<GBrep, String> {
    let n = profiles.len();
    if n < 2 {
        return Err("loft: two outlines at least".into());
    }
    let mut out = Vec::new();
    for p in profiles {
        let s = Outline::new(p)?;
        if s.shapes.len() != 1 {
            return Err("loft: an outline of several regions".into());
        }
        out.push(s);
    }
    if out.iter().any(|s| s.shapes[0].len() != out[0].shapes[0].len()) {
        return Err("loft: outlines with different numbers of holes".into());
    }
    let c: Vec<P3> = out.iter().map(|s| s.centre()).collect();
    let mut secs = Vec::new();
    for (k, s) in out.into_iter().enumerate() {
        // Every outline faces the way its middle goes.
        let way = sub(c[(k + 1).min(n - 1)], c[k.max(1) - 1]);
        let f = dot(s.ax.z, way);
        if !(f.abs() > 0.02 * len(way)) || !(len(way) > 10.0 * TOL) {
            return Err("loft: the way of the loft lies in an outline's plane".into());
        }
        let s = if f < 0.0 { s.flipped() } else { s };
        secs.push(s);
    }
    let caps = [Ax { o: secs[0].ax.o, z: mul(secs[0].ax.z, -1.0), x: secs[0].ax.x, y: mul(secs[0].ax.y, -1.0) }, secs[n - 1].ax];
    let strips = around(secs, &c)?.into_iter().map(|s| strip(s, ruled)).collect::<R<Vec<_>>>()?;
    let g = assemble(&[strips], Some(caps))?;
    finish(g, Expect { volume: None, apart: false, off: OFF })
}

/// The sections of each loop: the outer ones, then those of each hole, which goes to the hole
/// that lies as it does in the next outline, seen from the outline's middle and by its size.
pub(crate) fn around(outs: Vec<Outline>, c: &[P3]) -> R<Vec<Vec<Section>>> {
    let size = |l: &[Piece], c: P3| l.iter().map(|p| dist(p.a(), c) + dist(p.mid(), c)).sum::<f64>() / (2 * l.len()) as f64;
    let one = |ax: Ax, l: &[Piece], c: P3| Section { ax, c, r: size(l, c), l: l.to_vec() };
    let holes: Vec<Vec<Section>> = outs.iter().map(|s| s.shapes[0][1..].iter().map(|l| {
        // Whole curves have their middle at the centre, others at the mean along the outline.
        let c = match l.as_slice() {
            [p] if p.whole() => conic_parts(&p.c).map_or(p.mid(), |x| x.0),
            _ => {
                let len: f64 = l.iter().map(|p| p.length()).sum();
                l.iter().fold([0.0; 3], |m, p| madd(m, add(add(p.a(), p.b()), mul(p.mid(), 2.0)), 0.25 * p.length() / len))
            }
        };
        one(s.ax, l, c)
    }).collect()).collect();
    let mut all: Vec<Vec<Section>> = vec![outs.iter().zip(c).map(|(s, c)| one(s.ax, &s.shapes[0][0], *c)).collect()];
    let m = holes[0].len();
    let mut last: Vec<usize> = Vec::new();
    for (k, hs) in holes.into_iter().enumerate() {
        let mut order: Vec<usize> = (0..m).collect();
        if k > 0 && m > 0 {
            let before: Vec<(P3, f64)> = last.iter().map(|&i| { let s: &Section = &all[1 + i][k - 1]; (s.c, s.r) }).collect();
            let turn = over(outs[k - 1].ax.z, outs[k].ax.z, sub(c[k], c[k - 1]));
            let (r0, r1) = (all[0][k - 1].r, all[0][k].r);
            let off = |i: usize, j: usize| {
                let (p, q) = (mul(turn(sub(before[i].0, c[k - 1])), 1.0 / r0), mul(sub(hs[j].c, c[k]), 1.0 / r1));
                dist(p, q) + (before[i].1 / r0 - hs[j].r / r1).abs()
            };
            let (mut from, mut to): (Vec<usize>, Vec<usize>) = ((0..m).collect(), (0..m).collect());
            while !from.is_empty() {
                let (a, b) = (0..from.len()).flat_map(|a| (0..to.len()).map(move |b| (a, b))).min_by(|x, y| off(from[x.0], to[x.1]).total_cmp(&off(from[y.0], to[y.1]))).unwrap();
                order[from.remove(a)] = to.remove(b);
            }
        }
        if k == 0 {
            all.extend((0..m).map(|_| Vec::new()));
            last = (0..m).collect();
        }
        let mut hs: Vec<Option<Section>> = hs.into_iter().map(Some).collect();
        for i in 0..m {
            all[1 + i].extend(hs[order[i]].take());
        }
    }
    Ok(all)
}

/// The walls through one loop's sections.
pub(crate) fn strip(mut secs: Vec<Section>, ruled: bool) -> R<Strip> {
    let n = secs.len();
    matched(&mut secs)?;
    let secs2: Vec<&Vec<Piece>> = secs.iter().map(|s| &s.l).collect();
    let mut strip = None;
    if !ruled && n > 2 {
        strip = smooth(&secs2)?;
    }
    Ok(match strip {
        Some(s) => s,
        None => {
            // Outlines a straight loft passes anyway leave no trace in a smooth one.
            let secs2 = if ruled { secs2 } else { vec![secs2[0], secs2[n - 1]] };
            let mut s = Strip { sec: secs2.iter().map(|l| l.to_vec()).collect(), ..Default::default() };
            for w in secs2.windows(2) {
                let rails = w[0].iter().zip(w[1]).map(|(a, b)| straight_rail(a.a(), b.a())).collect::<R<_>>()?;
                let walls = w[0].iter().zip(w[1]).map(|(a, b)| between(a, b).map(Some)).collect::<R<_>>()?;
                s.rail.push(rails);
                s.wall.push(walls);
            }
            s
        }
    })
}

/// The turn from direction a to b; where the two are all but opposite, by the way between.
fn over(a: P3, b: P3, way: P3) -> impl Fn(P3) -> P3 {
    let w = if dot(a, b) < -0.9 && len(way) > 0.0 { unit(way) } else { b };
    let (first, then) = (tilt(a, w), tilt(w, b));
    let direct = w == b;
    move |p| if direct { first(p) } else { then(first(p)) }
}

/// Brings all sections to the same count of pieces, each starting at its match.
pub(crate) fn matched(s: &mut [Section]) -> R<()> {
    let count = |x: &Section| if x.l.len() == 1 && x.l[0].whole() { 0 } else { x.l.len() };
    let most = s.iter().map(count).max().unwrap();
    if most > 200 {
        return Err("loft: outlines of too many pieces".into());
    }
    let r = s.iter().position(|x| count(x) == most).unwrap();
    // From there outwards, each to its neighbour.
    let order = (r + 1..s.len()).map(|k| (k, k - 1)).chain((0..r).rev().map(|k| (k, k + 1)));
    for (k, from) in order.collect::<Vec<_>>() {
        // The neighbour's corners as seen from this section's middle, in its plane.
        let turn = over(s[from].ax.z, s[k].ax.z, mul(sub(s[k].c, s[from].c), if k > from { 1.0 } else { -1.0 }));
        let want: Vec<P3> = s[from].l.iter().map(|p| mul(turn(sub(p.a(), s[from].c)), 1.0 / s[from].r)).collect();
        // Shares of the outline's length up to each corner.
        let lens: Vec<f64> = s[from].l.iter().map(|p| p.length()).collect();
        let n = count(&s[k]);
        s[k].l = if n == 0 { split_whole(&s[k], &want, &lens)? } else { split_corners(&s[k], &want, &lens) };
    }
    Ok(())
}

/// A whole circle or ellipse split where it lies in the directions of the wanted corners.
fn split_whole(s: &Section, want: &[P3], lens: &[f64]) -> R<Vec<Piece>> {
    let p = &s.l[0];
    let (_, a, b) = conic_parts(&p.c).ok_or("loft: this outline")?;
    let at = |d: P3| (dot(d, b) / dot(b, b)).atan2(dot(d, a) / dot(a, a));
    let start = at(want[0]);
    if want.len() == 1 {
        return Ok(vec![p.restarted(start)]);
    }
    let mut ts: Vec<f64> = vec![start];
    for d in &want[1..] {
        let last = ts[ts.len() - 1];
        ts.push(last + (at(*d) - last).rem_euclid(TAU));
    }
    ts.push(start + TAU);
    // Corners that do not go round in order (an outline not seen whole from its middle), or crowd.
    if ts.windows(2).any(|w| !(w[1] - w[0] > 0.02)) {
        let all: f64 = lens.iter().sum();
        let mut sum = 0.0;
        for (i, l) in lens.iter().enumerate() {
            sum += l;
            ts[i + 1] = start + TAU * sum / all;
        }
    }
    Ok(ts.windows(2).map(|w| p.part(w[0], w[1]).normal()).collect())
}

/// An outline of corners, each given to one of the wanted corners in order, and split where a
/// wanted corner has none.
fn split_corners(s: &Section, want: &[P3], lens: &[f64]) -> Vec<Piece> {
    let (n, m) = (s.l.len(), want.len());
    let have: Vec<P3> = s.l.iter().map(|p| mul(sub(p.a(), s.c), 1.0 / s.r)).collect();
    let cost = |i: usize, j: usize| { let d = sub(have[i % n], want[j % m]); dot(d, d) };
    // The cheapest assignment in cyclic order: corner i0 to wanted 0's place or later, for every
    // start; ties go to the first (the outlines' own order).
    let mut best: (f64, Vec<usize>) = (f64::INFINITY, Vec::new());
    for first in 0..m {
        // f[i][j]: corners 0..=i placed, corner i at wanted first + j.
        let mut f = vec![vec![f64::INFINITY; m]; n];
        let mut via = vec![vec![0usize; m]; n];
        f[0][0] = cost(0, first);
        for i in 1..n {
            let (mut low, mut at) = (f64::INFINITY, 0);
            for j in i..m {
                if f[i - 1][j - 1] < low {
                    (low, at) = (f[i - 1][j - 1], j - 1);
                }
                f[i][j] = low + cost(i, first + j);
                via[i][j] = at;
            }
        }
        let j = (0..m).min_by(|&a, &b| f[n - 1][a].total_cmp(&f[n - 1][b])).unwrap();
        if f[n - 1][j] < best.0 - 1e-9 {
            let mut place = vec![0; n];
            let mut j1 = j;
            for i in (0..n).rev() {
                place[i] = first + j1;
                j1 = via[i][j1];
            }
            best = (f[n - 1][j], place);
        }
    }
    let place = best.1;
    // Pieces in the wanted order: piece i covers the wanted pieces from its corner to the next.
    let mut out: Vec<Option<Piece>> = vec![None; m];
    for i in 0..n {
        let (a, b) = (place[i], if i + 1 < n { place[i + 1] } else { place[0] + m });
        let p = &s.l[i];
        let all: f64 = (a..b).map(|j| lens[j % m]).sum();
        let mut sum = 0.0;
        let mut t = p.t0;
        for j in a..b {
            sum += lens[j % m];
            let t1 = if j + 1 == b { p.t1 } else { at_share(p, sum / all) };
            out[j % m] = Some(if b - a == 1 { p.clone() } else { p.part(t, t1) });
            t = t1;
        }
    }
    out.into_iter().flatten().collect()
}

/// The parameter at a share of the piece's length.
pub(crate) fn at_share(p: &Piece, f: f64) -> f64 {
    if !matches!(p.c, Curve::Nurbs(_) | Curve::Ellipse { .. }) {
        return p.t0 + (p.t1 - p.t0) * f;
    }
    const M: usize = 256;
    let ts: Vec<f64> = (0..=M).map(|i| p.t0 + (p.t1 - p.t0) * i as f64 / M as f64).collect();
    let mut sum = vec![0.0];
    for w in ts.windows(2) {
        sum.push(sum[sum.len() - 1] + dist(p.c.at(w[0]), p.c.at(w[1])));
    }
    let want = f * sum[M];
    let k = sum.windows(2).position(|w| want <= w[1]).unwrap_or(M - 1);
    ts[k] + (ts[k + 1] - ts[k]) * (want - sum[k]) / (sum[k + 1] - sum[k])
}

pub(crate) fn straight_rail(a: P3, b: P3) -> R<Rail> {
    if !(dist(a, b) > 10.0 * TOL) {
        return Err("loft: two outlines meet in a corner".into());
    }
    Ok(Rail::Way(Piece::line(a, b)))
}

/// Matching pieces as Bezier poles over common spans of [0, 1].
pub(crate) fn common(ps: &[&Piece]) -> (Vec<f64>, usize, Vec<Vec<Vec<P3>>>) {
    let (n, deg) = ps.iter().map(|p| needs(p)).fold((1, 1), |a, b| (a.0.max(b.0), a.1.max(b.1)));
    let br = (0..=n).map(|k| k as f64 / n as f64).collect();
    (br, deg, ps.iter().map(|p| spans(p, n, deg)).collect())
}

/// Along a station's edge, u = (t - t0) / (t1 - t0) at height v.
pub(crate) fn along(p: &Piece, v: f64) -> PCurve {
    let k = 1.0 / (p.t1 - p.t0);
    iso_v(-p.t0 * k, k, v)
}

/// The straight lines between two matching pieces.
pub(crate) fn between(a: &Piece, b: &Piece) -> R<Wall> {
    let (r0, r1) = (sub(b.a(), a.a()), sub(b.b(), a.b()));
    if a.is_line() && b.is_line() {
        let n = cross(sub(a.b(), a.a()), r0);
        let ln = len(n);
        // Four corners in a plane: flat, if they go round.
        if ln > 0.0 && dot(sub(b.b(), a.a()), n).abs() <= 1e-10 * ln {
            let n = mul(n, 1.0 / ln);
            let q = [a.a(), a.b(), b.b(), b.a()];
            if (0..4).any(|i| !(dot(cross(sub(q[(i + 1) % 4], q[i]), sub(q[(i + 2) % 4], q[(i + 1) % 4])), n) > 0.0)) {
                return Err("loft: a side twists over itself".into());
            }
            return Ok(plane(a.a(), n, sub(a.b(), a.a())));
        }
    }
    if let (Curve::Circle { ax: x, r: ra }, Curve::Circle { ax: y, r: rb }) = (&a.c, &b.c) {
        let c = sub(y.o, x.o);
        let h = dot(c, x.z);
        let flat = len(cross(x.z, y.z)) <= 1e-12 && dot(x.z, y.z) > 0.0;
        let aim = |p: &Piece, o: P3| unit(sub(p.a(), o));
        let same = ((a.t1 - a.t0) - (b.t1 - b.t0)).abs() <= 1e-10 && dist(aim(a, x.o), aim(b, y.o)) <= 1e-10;
        if flat && same && h.abs() > 10.0 * TOL && len(sub(c, mul(x.z, h))) <= 1e-9 {
            let up = h.signum();
            let slant = ((rb - ra).powi(2) + h * h).sqrt();
            let surf = if (ra - rb).abs() <= 1e-9 { Surface::Cyl(*x, *ra) } else { Surface::Cone(*x, *ra, (up * (rb - ra)).atan2(h.abs())) };
            return Ok(Wall { surf, pcs: Some([iso_v(0.0, 1.0, 0.0), iso_u(a.t1, 0.0, up), iso_v(a.t0 - b.t0, 1.0, up * slant), iso_u(a.t0, 0.0, up)]) });
        }
    }
    let (br, deg, s) = common(&[a, b]);
    // The same piece moved: an extrusion.
    if !a.is_line() && s[0].iter().flatten().zip(s[1].iter().flatten()).all(|(p, q)| dist(sub(*q, *p), r0) <= 1e-10) {
        let d = unit(r0);
        let least = (0..=16).map(|k| { let t = a.c.d1(a.t0 + (a.t1 - a.t0) * k as f64 / 16.0).1; len(cross(unit(t), d)) }).fold(1.0, f64::min);
        if least > 1e-3 {
            return push_wall(a, (a, 0.0), (b, a.t0 - b.t0), d);
        }
    }
    let ku = knots(&br, deg, if deg == 7 { 4 } else { 1 });
    let (p, q) = (knit(&br, &s[0], &ku), knit(&br, &s[1], &ku));
    let surf = surface(ku, Knots { deg: 1, k: vec![0.0, 0.0, 1.0, 1.0] }, p.into_iter().zip(q).map(|(p, q)| vec![p, q]).collect());
    Ok(Wall { surf, pcs: Some([along(a, 0.0), iso_u(1.0, 0.0, 1.0 / len(r1)), along(b, 1.0), iso_u(0.0, 0.0, 1.0 / len(r0))]) })
}

/// Up to this many outlines, one polynomial runs through them.
const ONE: usize = 9;

/// The polynomial through values at v[0], v[1], ...: its Bezier poles over [v0, vn] as weights of
/// the values.
pub(crate) fn polynomial(v: &[f64]) -> Vec<Vec<f64>> {
    let n = v.len();
    let x: Vec<f64> = v.iter().map(|x| (x - v[0]) / (v[n - 1] - v[0])).collect();
    // The values in terms of the poles are the Bernstein polynomials; inverted.
    let binom = |k: usize| (0..k).fold(1.0, |b, i| b * (n - 1 - i) as f64 / (i + 1) as f64);
    let a = (0..n).map(|k| (0..n).map(|i| binom(i) * x[k].powi(i as i32) * (1.0 - x[k]).powi((n - 1 - i) as i32)).collect()).collect();
    let one = (0..n).map(|k| (0..n).map(|i| if i == k { 1.0 } else { 0.0 }).collect()).collect();
    solve(a, one)
}

/// The cubic spline through values at v[0], v[1], ...: the slopes there as weights of the values.
/// Twice continuously differentiable, with one polynomial over the first two spans and one over
/// the last two.
fn slopes(v: &[f64]) -> Vec<Vec<f64>> {
    let n = v.len();
    let h: Vec<f64> = v.windows(2).map(|w| w[1] - w[0]).collect();
    let mut a = vec![vec![0.0; n]; n];
    let mut b = vec![vec![0.0; n]; n];
    for i in 1..n - 1 {
        (a[i][i - 1], a[i][i], a[i][i + 1]) = (1.0 / h[i - 1], 2.0 / h[i - 1] + 2.0 / h[i], 1.0 / h[i]);
        let (p, q) = (3.0 / (h[i - 1] * h[i - 1]), 3.0 / (h[i] * h[i]));
        (b[i][i - 1], b[i][i], b[i][i + 1]) = (-p, p - q, q);
    }
    // Equal third derivatives on both sides of the second and the last but one value.
    for (row, i) in [(0, 1), (n - 1, n - 2)] {
        let (p, q) = (h[i - 1], h[i]);
        // f''' = 6 (m0 + m1) / h² - 12 (f1 - f0) / h³.
        (a[row][i - 1], a[row][i], a[row][i + 1]) = (1.0 / (p * p), 1.0 / (p * p) - 1.0 / (q * q), -1.0 / (q * q));
        let (p3, q3) = (2.0 / (p * p * p), 2.0 / (q * q * q));
        (b[row][i - 1], b[row][i], b[row][i + 1]) = (-p3, p3 + q3, -q3);
    }
    solve(a, b)
}

/// a x = b by elimination with row exchange.
pub(crate) fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    let n = a.len();
    for c in 0..n {
        let r = (c..n).max_by(|&x, &y| a[x][c].abs().total_cmp(&a[y][c].abs())).unwrap();
        a.swap(c, r);
        b.swap(c, r);
        for r in 0..n {
            if r == c || a[r][c] == 0.0 {
                continue;
            }
            let f = a[r][c] / a[c][c];
            for k in 0..n {
                a[r][k] -= f * a[c][k];
            }
            for k in 0..b[r].len() {
                b[r][k] -= f * b[c][k];
            }
        }
    }
    (0..n).map(|i| b[i].iter().map(|x| x / a[i][i]).collect()).collect()
}

/// Points a piece's shape hangs on: corners, and poles of its curves. A loft's outlines are as far
/// apart as these are on average, as in OCCT's lofts, so that both make one shape.
pub(crate) fn hangers(p: &Piece) -> Vec<P3> {
    if let Some(q) = poles(&p.c) {
        return q;
    }
    let mut out = vec![p.a()];
    if p.whole() {
        // The poles of the polynomial of degree 14 in the angle.
        let x: Vec<f64> = (0..15).map(|k| 0.5 - 0.5 * (std::f64::consts::PI * k as f64 / 14.0).cos()).collect();
        let q: Vec<P3> = x.iter().map(|x| p.c.at(p.t0 + (p.t1 - p.t0) * x)).collect();
        return polynomial(&x).iter().map(|w| w.iter().zip(&q).fold([0.0; 3], |s, (w, q)| madd(s, *q, *w))).collect();
    }
    if conic_parts(&p.c).is_some() {
        // The corners of the tangents, in steps of a quarter turn or less.
        let n = ((p.t1 - p.t0) / 1.6).ceil().max(1.0) as usize;
        let h = (p.t1 - p.t0) / n as f64;
        for k in 0..n {
            let (q, d) = p.c.d1(p.t0 + h * k as f64);
            out.push(madd(q, d, (0.5 * h).tan()));
            out.push(p.c.at(p.t0 + h * (k + 1) as f64));
        }
    } else {
        out.push(p.b());
    }
    out
}

/// One side's outlines as poles over common knots.
struct Skin {
    ku: Knots,
    cols: Vec<Vec<P3>>,
}

/// The product of a curve and a number that both run over one span, from their Bezier poles.
fn product(p: &[P3], f: &[f64]) -> Vec<P3> {
    let (a, b) = (p.len() - 1, f.len() - 1);
    let binom = |n: usize, k: usize| (0..k).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64);
    let mut out = vec![[0.0; 3]; a + b + 1];
    for (i, p) in p.iter().enumerate() {
        for (j, f) in f.iter().enumerate() {
            out[i + j] = madd(out[i + j], *p, f * binom(a, i) * binom(b, j) / binom(a + b, i + j));
        }
    }
    out
}

/// Where all outlines go on smoothly from one piece to the next, the sides must do so between them too.
/// Lofted by themselves they need not: the speeds of the two pieces there stand in another relation in
/// each outline, and in between the mean of one side's directions is not that of the other's. So both
/// sides leave the joint along one lofted direction, each with a lofted speed of its own. The poles of
/// the second and the last but one row of each side where that changes something, span by span.
fn smooth_joints(skins: &[Skin], round: bool, parts: &dyn Fn(&[P3]) -> Vec<Vec<P3>>) -> Vec<[Option<Vec<Vec<P3>>>; 2]> {
    let m = skins.len();
    let mut out = vec![[None, None]; m];
    // Beyond four outlines through one polynomial the products' degree gets too high.
    let q = parts(&vec![[0.0; 3]; skins[0].cols.len()])[0].len() - 1;
    if m < 2 || q > 4 || crate::budget::env_on!("BZK_NO_SMOOTH_LOFT_JOINTS") {
        return out;
    }
    for j in 0..m {
        let i = (j + 1) % m;
        let (a, b) = (&skins[j], &skins[i]);
        // A row between two joints belongs to one of them only.
        if (i == 0 && !round) || a.ku.n() < 4 || b.ku.n() < 4 {
            continue;
        }
        let na = a.ku.n();
        let w: Vec<(P3, P3, P3)> = a.cols.iter().zip(&b.cols).map(|(a, b)| (a[na - 1], sub(a[na - 1], a[na - 2]), sub(b[1], b[0]))).collect();
        if !w.iter().all(|(_, x, y)| dot(*x, *y) > 0.0 && len(cross(*x, *y)) <= 1e-7 * len(*x) * len(*y)) {
            continue;
        }
        let r: Vec<f64> = w.iter().map(|(_, x, y)| (len(*x) / len(*y)).sqrt()).collect();
        if r.iter().all(|x| (x / r[0] - 1.0).abs() <= 1e-10) {
            continue;
        }
        let number = |f: &dyn Fn(f64) -> f64| parts(&r.iter().map(|x| [f(*x), 0.0, 0.0]).collect::<Vec<_>>()).iter().map(|p| p.iter().map(|x| x[0]).collect::<Vec<_>>()).collect::<Vec<_>>();
        let (up, down) = (number(&|x| x), number(&|x| 1.0 / x));
        // Forwards everywhere.
        let least = |p: &Vec<f64>| (0..=32).map(|k| {
            let (x, mut b) = (k as f64 / 32.0, p.clone());
            for n in (1..b.len()).rev() {
                (0..n).for_each(|i| b[i] += x * (b[i + 1] - b[i]));
            }
            b[0]
        }).fold(f64::INFINITY, f64::min);
        if !up.iter().chain(&down).all(|p| least(p) > 0.05) {
            continue;
        }
        let o = parts(&w.iter().map(|w| w.0).collect::<Vec<_>>());
        let d = parts(&w.iter().zip(&r).map(|((_, x, _), r)| mul(*x, 1.0 / r)).collect::<Vec<_>>());
        let row = |f: &[Vec<f64>], s: f64| -> Vec<Vec<P3>> {
            o.iter().zip(&d).zip(f).map(|((o, d), f)| product(o, &vec![1.0; q + 1]).into_iter().zip(product(d, f)).map(|(o, d)| madd(o, d, s)).collect()).collect()
        };
        out[j][1] = Some(row(&up, -1.0));
        out[i][0] = Some(row(&down, 1.0));
    }
    out
}

/// The walls of a smooth loft; None where it is straight.
fn smooth(secs: &[&Vec<Piece>]) -> R<Option<Strip>> {
    let (n, m) = (secs.len(), secs[0].len());
    // Heights: the root mean square way of the outlines' points from one to the next.
    let hang: Vec<Vec<P3>> = secs.iter().map(|l| l.iter().flat_map(hangers).collect()).collect();
    let mut v = vec![0.0];
    for (k, w) in secs.windows(2).enumerate() {
        // Where matching pieces are of different kinds, their ends and middles.
        let d = if hang[k].len() == hang[k + 1].len() {
            (hang[k].iter().zip(&hang[k + 1]).map(|(a, b)| dot(sub(*a, *b), sub(*a, *b))).sum::<f64>() / hang[k].len() as f64).sqrt()
        } else {
            w[0].iter().zip(w[1]).map(|(a, b)| dist(a.a(), b.a()) + dist(a.mid(), b.mid())).sum::<f64>() / (2 * m) as f64
        };
        if !(d > 10.0 * TOL) {
            return Err("loft: two outlines in one place".into());
        }
        v.push(v[v.len() - 1] + d);
    }
    let one = n <= ONE;
    let w = if one { polynomial(&v) } else { slopes(&v) };
    let br = if one { vec![v[0], v[n - 1]] } else { v.clone() };
    let kv = if one { knots(&br, n - 1, 1) } else { knots(&br, 3, 1) };
    // Through one point of each outline: the Bezier poles over each span.
    let parts = |d: &[P3]| -> Vec<Vec<P3>> {
        let mix = |k: usize| (0..n).fold([0.0; 3], |s, i| madd(s, d[i], w[k][i]));
        if one {
            let mut p: Vec<P3> = (0..n).map(mix).collect();
            (p[0], p[n - 1]) = (d[0], d[n - 1]);
            return vec![p];
        }
        // From values and slopes.
        (0..n - 1)
            .map(|k| {
                let h = (v[k + 1] - v[k]) / 3.0;
                vec![d[k], madd(d[k], mix(k), h), madd(d[k + 1], mix(k + 1), -h), d[k + 1]]
            })
            .collect()
    };
    let through = |d: &[P3]| -> Vec<P3> {
        let mut p = parts(d);
        if one { p.remove(0) } else { knit(&br, &p, &kv) }
    };
    let mut strip = Strip { sec: vec![secs[0].clone(), secs[n - 1].clone()], ..Default::default() };
    let mut straight = true;
    let mut walls = Vec::new();
    let mut rails = Vec::new();
    let skins: Vec<Skin> = (0..m)
        .map(|j| {
            let (ub, deg, s) = common(&secs.iter().map(|s| &s[j]).collect::<Vec<_>>());
            let ku = knots(&ub, deg, if deg == 7 { 4 } else { 1 });
            let cols = s.iter().map(|s| knit(&ub, s, &ku)).collect();
            Skin { ku, cols }
        })
        .collect();
    let round = (0..n).all(|k| dist(secs[k][m - 1].b(), secs[k][0].a()) <= 10.0 * TOL);
    let bends = smooth_joints(&skins, round, &parts);
    for (j, skin) in skins.into_iter().enumerate() {
        let ps: Vec<&Piece> = secs.iter().map(|s| &s[j]).collect();
        let corners: Vec<P3> = ps.iter().map(|p| p.a()).collect();
        rails.push(Rail::Way(Piece { c: spline(kv.clone(), through(&corners)), t0: v[0], t1: v[n - 1] }));
        let Skin { ku, cols } = skin;
        for (k, c) in cols.iter().enumerate() {
            let f = v[k] / v[n - 1];
            straight &= c.iter().enumerate().all(|(i, p)| dist(*p, add(mul(cols[0][i], 1.0 - f), mul(cols[n - 1][i], f))) <= 1e-9);
        }
        let ends = [ps[0], ps[n - 1]];
        // Arcs about one axis, alike in angle: a spline turned about it.
        if let Some((o, z)) = coaxial(&ps) {
            let meridian = spline(kv.clone(), through(&corners));
            let sweep = ps[0].t1 - ps[0].t0;
            let pcs = [iso_v(-ends[0].t0, 1.0, v[0]), iso_u(sweep, 0.0, 1.0), iso_v(-ends[1].t0, 1.0, v[n - 1]), iso_u(0.0, 0.0, 1.0)];
            walls.push(Some(Wall { surf: Surface::Revolution(Box::new(meridian), o, z), pcs: Some(pcs) }));
            continue;
        }
        let across = |i: usize| cols.iter().map(|c| c[i]).collect::<Vec<_>>();
        let [first, last] = &bends[j];
        let (rows, kr): (Vec<Vec<P3>>, Knots) = if first.is_none() && last.is_none() {
            ((0..ku.n()).map(|i| through(&across(i))).collect(), kv.clone())
        } else {
            // The rows next to the smooth joints as those say, all of their degree.
            let nu = ku.n();
            let q = kv.deg;
            let kr = if one { knots(&br, 2 * q, 1) } else { knots(&br, 2 * q, q + 1) };
            let rows = (0..nu)
                .map(|i| {
                    let p = match (first, last) {
                        (Some(b), _) if i == 1 => b.clone(),
                        (_, Some(b)) if i + 2 == nu => b.clone(),
                        _ => parts(&across(i)).iter().map(|p| product(p, &vec![1.0; q + 1])).collect(),
                    };
                    if one { p[0].clone() } else { knit(&br, &p, &kr) }
                })
                .collect();
            (rows, kr)
        };
        let surf = surface(ku, kr, rows.clone());
        // All poles in a plane: flat, if the lines across nowhere turn back.
        let nm = surf.normal(0.5, 0.5 * v[n - 1]);
        if len(nm) > 0.0 {
            let nm = unit(nm);
            let o = rows[0][0];
            if rows.iter().flatten().all(|p| dot(sub(*p, o), nm).abs() <= 1e-10) {
                for a in 0..=8 {
                    for b in 0..=16 {
                        if !(dot(surf.normal(a as f64 / 8.0, v[n - 1] * b as f64 / 16.0), nm) > 0.0) {
                            return Err("loft: a side folds over itself".into());
                        }
                    }
                }
                walls.push(Some(plane(o, nm, sub(ends[0].b(), ends[0].a()))));
                continue;
            }
        }
        walls.push(Some(Wall { surf, pcs: Some([along(ends[0], v[0]), iso_u(1.0, 0.0, 1.0), along(ends[1], v[n - 1]), iso_u(0.0, 0.0, 1.0)]) }));
    }
    if straight {
        return Ok(None);
    }
    strip.rail.push(rails);
    strip.wall.push(walls);
    Ok(Some(strip))
}

/// The common axis of arcs in parallel planes that start in one direction and turn alike.
fn coaxial(ps: &[&Piece]) -> Option<(P3, P3)> {
    let Curve::Circle { ax, .. } = &ps[0].c else { return None };
    let aim = |p: &Piece, o: P3| unit(sub(p.a(), o));
    let e = aim(ps[0], ax.o);
    ps.iter()
        .all(|p| {
            let Curve::Circle { ax: y, .. } = &p.c else { return false };
            let c = sub(y.o, ax.o);
            len(cross(ax.z, y.z)) <= 1e-12
                && dot(ax.z, y.z) > 0.0
                && len(sub(c, mul(ax.z, dot(c, ax.z)))) <= 1e-9
                && ((p.t1 - p.t0) - (ps[0].t1 - ps[0].t0)).abs() <= 1e-10
                && dist(aim(p, y.o), e) <= 1e-10
        })
        .then_some((ax.o, ax.z))
}
