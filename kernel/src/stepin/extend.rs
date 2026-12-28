//! Surfaces that end just short of the face they should meet. The last polynomial piece of a
//! spline goes on past its end by itself: the same surface on a slightly longer domain.

use super::*;

/// Lines of homogeneous poles along the extended direction, on knots k of degree p, continued from
/// the domain's end b to b + by. The poles are the blossoms of the last piece at the new knots.
fn at_end(k: &[f64], p: usize, lines: &[Vec<[f64; 4]>], by: f64) -> Option<(Vec<f64>, Vec<Vec<[f64; 4]>>)> {
    let n = lines.len();
    if k.len() != n + p + 1 || n < p + 1 {
        return None;
    }
    let b = k[n];
    if k[n..].iter().any(|&x| x != b) {
        return None;
    }
    // The last span: k[s] < b = k[s + 1], governed by the poles s - p ..= s.
    let s = (0..n).rev().find(|&i| k[i] < b)?;
    if s != n - 1 {
        return None;
    }
    let nk: Vec<f64> = k.iter().map(|&x| if x == b { b + by } else { x }).collect();
    let mut out = lines.to_vec();
    for i in s - p..=s {
        let mut d: Vec<Vec<[f64; 4]>> = lines[s - p..=s].to_vec();
        for r in 1..=p {
            let x = nk[i + r];
            for j in (r..=p).rev() {
                let (lo, hi) = (k[s - p + j], k[s + 1 + j - r]);
                let a = (x - lo) / (hi - lo);
                d[j] = d[j - 1].iter().zip(&d[j]).map(|(u, v)| [0, 1, 2, 3].map(|m| (1.0 - a) * u[m] + a * v[m])).collect();
            }
        }
        out[i] = d.swap_remove(p);
    }
    let sound = out.iter().flatten().all(|q| q[3] > 0.0 && q.iter().all(|x| x.is_finite()));
    sound.then_some((nk, out))
}

/// The line of poles at parameter x across lines of poles on knots k of degree p.
pub(super) fn line_at(k: &[f64], p: usize, lines: &[Vec<[f64; 4]>], x: f64) -> Option<Vec<[f64; 4]>> {
    let n = lines.len();
    if k.len() != n + p + 1 || n < p + 1 {
        return None;
    }
    let s = (p..n).rev().find(|&i| k[i] <= x && k[i] < k[i + 1])?;
    let mut d: Vec<Vec<[f64; 4]>> = lines[s - p..=s].to_vec();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let (lo, hi) = (k[s - p + j], k[s + 1 + j - r]);
            let a = (x - lo) / (hi - lo);
            d[j] = d[j - 1].iter().zip(&d[j]).map(|(u, v)| [0, 1, 2, 3].map(|m| (1.0 - a) * u[m] + a * v[m])).collect();
        }
    }
    d.pop()
}

fn longer(k: &Knots, lines: &[Vec<[f64; 4]>], by: [f64; 2]) -> Option<(Knots, Vec<Vec<[f64; 4]>>)> {
    let (mut kk, mut l) = (k.k.clone(), lines.to_vec());
    if by[1] > 0.0 {
        (kk, l) = at_end(&kk, k.deg, &l, by[1])?;
    }
    if by[0] > 0.0 {
        // The start is the end of the reversed one.
        let back: Vec<f64> = kk.iter().rev().map(|x| -x).collect();
        l.reverse();
        let (b, mut m) = at_end(&back, k.deg, &l, by[0])?;
        m.reverse();
        kk = b.iter().rev().map(|x| -x).collect();
        l = m;
    }
    Some((Knots { deg: k.deg, k: kk }, l))
}

/// A spline curve continued by by[0] before its start and by[1] after its end, in parameters.
pub(super) fn curve(c: &Curve, by: [f64; 2]) -> Option<Curve> {
    let Curve::Nurbs(n) = c else { return None };
    if n.periodic {
        return None;
    }
    let lines: Vec<Vec<[f64; 4]>> = n.pw.iter().map(|q| vec![*q]).collect();
    let (k, l) = longer(&n.kn, &lines, by)?;
    let poles: Vec<P3> = l.iter().map(|q| [q[0][0] / q[0][3], q[0][1] / q[0][3], q[0][2] / q[0][3]]).collect();
    let w: Vec<f64> = l.iter().map(|q| q[0][3]).collect();
    let (ks, ms) = k.distinct();
    Some(Curve::Nurbs(Shared::new(Nurbs::new(k.deg, &poles, if n.rational { Some(&w) } else { None }, &ks, &ms))))
}

/// The surface continued past the ends of its domain: by[d][0] before the start of direction d,
/// by[d][1] after its end, in parameters. None where it has no such end.
pub(super) fn surface(s: &Surface, by: [[f64; 2]; 2]) -> Option<Surface> {
    let out = match s {
        Surface::Nurbs(ns) => {
            let (nu, nv) = (ns.ku.n(), ns.kv.n());
            let mut lines: Vec<Vec<[f64; 4]>> = ns.pw.chunks(nv).map(<[_]>::to_vec).collect();
            let (mut ku, mut kv) = (ns.ku.clone(), ns.kv.clone());
            if by[0] != [0.0; 2] {
                (ku, lines) = longer(&ku, &lines, by[0])?;
            }
            if by[1] != [0.0; 2] {
                let turned: Vec<Vec<[f64; 4]>> = (0..nv).map(|j| (0..nu).map(|i| lines[i][j]).collect()).collect();
                let (k, t) = longer(&kv, &turned, by[1])?;
                kv = k;
                lines = (0..nu).map(|i| (0..nv).map(|j| t[j][i]).collect()).collect();
            }
            Surface::Nurbs(Shared::new(NurbsS::new(ku, kv, lines.concat(), ns.rational, 1e-7)))
        }
        Surface::Revolution(c, o, d) if by[0] == [0.0; 2] => Surface::Revolution(Box::new(curve(c, by[1])?), *o, *d),
        Surface::Extrusion(c, d) if by[1] == [0.0; 2] => Surface::Extrusion(Box::new(curve(c, by[0])?), *d),
        _ => return None,
    };
    // The old domain must carry the old surface.
    let ([u0, u1], [v0, v1]) = s.domain();
    let on = |a: f64, b: f64, i: usize| if a.is_finite() { a + (b - a) * i as f64 / 7.0 } else { i as f64 };
    let same = (0..8).all(|i| (0..8).all(|j| {
        let (u, v) = (on(u0, u1, i), on(v0, v1, j));
        let p = s.at(u, v);
        dist(p, out.at(u, v)) <= 1e-10 * (1.0 + len(p))
    }));
    same.then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    // One rational quarter circle in two pieces, extruded: continued, it stays on the cylinder.
    #[test]
    fn a_continued_arc_stays_on_its_circle() {
        let (s, c) = std::f64::consts::FRAC_PI_8.sin_cos();
        let k = 1.0 / c;
        let at = |i: usize| { let a = std::f64::consts::FRAC_PI_8 * i as f64; let r = if i % 2 == 1 { k } else { 1.0 }; [r * a.cos(), r * a.sin()] };
        let _ = s;
        let pw: Vec<[f64; 4]> = (0..5).flat_map(|i| {
            let (p, w) = (at(i), if i % 2 == 1 { c } else { 1.0 });
            [[p[0] * w, p[1] * w, 0.0, w], [p[0] * w, p[1] * w, 3.0 * w, w]]
        }).collect();
        let ns = NurbsS::new(Knots::from_mults(2, &[0., 1., 2.], &[3, 2, 3]), Knots::from_mults(1, &[0., 1.], &[2, 2]), pw, true, 1e-7);
        let old = Surface::Nurbs(Shared::new(ns));
        let new = surface(&old, [[0.1, 0.2], [0.0, 0.5]]).unwrap();
        assert_eq!(new.domain(), ([-0.1, 2.2], [0.0, 1.5]));
        for i in 0..=23 {
            let p = new.at(-0.1 + 0.1 * i as f64, 1.4);
            assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-12 && (p[2] - 4.2).abs() < 1e-12);
        }
        assert!(new.at(2.2, 0.0)[0] < -0.1);
    }
}
