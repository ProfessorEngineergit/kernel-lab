//! Blends of curved edges that meet at a sharp vertex: a mitre between sections that change.
//!
//! Both blends touch the common face T, where their contact lines cross. From there they are cut by
//! one another down to the contact of the blend that ends first; if the other one's contact then lies
//! further down the edge between the two side faces, that blend goes on alone over the first one's
//! side face. The crease is found point by point on the true sections of both.

use super::*;
use crate::gfillet_sweep as sw;
use free::{Free, Level, solve3};

/// Off: BZK_NO_CREASE.
pub(super) fn on() -> bool {
    !crate::budget::env_on!("BZK_NO_CREASE")
}

/// Where a blend ends at a mitre.
#[derive(Clone, Debug)]
pub(super) struct Joint {
    /// The parameters at its two contacts, and the outermost ones between them.
    pub(super) lt: [f64; 2],
    pub(super) span: [f64; 2],
    /// The crease, from contact 0 to contact 1 of the blend that ends first.
    curve: (Curve, f64, f64),
    /// The other's further curve on the first one's side face, from the crease to its own contact;
    /// `true` where this is the blend that goes on.
    more: Option<(Curve, f64, f64)>,
    /// The side face's surface as that curve was found on it, continued beyond its end.
    wall: Option<Surface>,
    longer: bool,
    /// The common face's side.
    t: usize,
}

const M: usize = 32;
const NONE: &str = "blend: neighbouring blends do not meet at a corner";

/// Both parameters and the place across b where the section point f of a lies on b.
type On = [f64; 3];

struct Two<'a> {
    a: &'a Free,
    b: &'a Free,
    /// The ends at which they meet.
    end: [usize; 2],
    t: usize,
    scale: f64,
}

impl Two<'_> {
    /// By how much a parameter is moved at once.
    fn range(f: &Free, end: usize) -> f64 {
        (f.own()[1] - f.own()[0]).max(2.0 * f.step(end))
    }

    /// Where the contacts on the common face cross.
    fn contacts(&self, x: [f64; 2]) -> Option<[f64; 2]> {
        let r = [Self::range(self.a, self.end[0]), Self::range(self.b, self.end[1])];
        let gap = |x: [f64; 2]| Some(sub(self.a.contact(x[0], self.t)?, self.b.contact(x[1], self.t)?));
        let mut x = x;
        for _ in 0..60 {
            let w = gap(x)?;
            let d = |k: usize| {
                let h = 1e-6 * r[k];
                let (mut p, mut q) = (x, x);
                p[k] += h;
                q[k] -= h;
                Some(mul(sub(gap(p)?, gap(q)?), 0.5 / h))
            };
            let (u, v) = (d(0)?, d(1)?);
            let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
            let det = uu * vv - uv * uv;
            if !(det > 1e-8 * uu * vv) {
                return None;
            }
            let (p, q) = (dot(u, w), dot(v, w));
            let dx = [(p * vv - q * uv) / det, (q * uu - p * uv) / det];
            let cut = (0..2).map(|k| dx[k].abs() / (0.25 * r[k])).fold(1.0, f64::max);
            (0..2).for_each(|k| x[k] -= dx[k] / cut);
            if (0..2).all(|k| dx[k].abs() < 1e-14 * (r[k] + x[k].abs())) {
                break;
            }
        }
        (len(gap(x)?) < 1e-10 * self.scale).then_some(x)
    }

    /// Where the section point f of a lies on b, from a guess.
    fn meet(&self, f: f64, x: On) -> Option<On> {
        let r = [Self::range(self.a, self.end[0]), Self::range(self.b, self.end[1]), 1.0];
        let gap = |x: On| Some(sub(self.a.point_at(x[0], f)?, self.b.point_at(x[1], x[2])?));
        let mut x = x;
        let mut last = f64::INFINITY;
        for _ in 0..60 {
            let w = gap(x)?;
            let mut d = [[0.0; 3]; 3];
            for k in 0..3 {
                let h = 1e-6 * r[k];
                let (mut p, mut q) = (x, x);
                p[k] += h;
                q[k] -= h;
                d[k] = mul(sub(gap(p)?, gap(q)?), 0.5 / h);
            }
            let dx = solve3([0, 1, 2].map(|i| [d[0][i], d[1][i], d[2][i]]), w)?;
            let cut = (0..3).map(|k| dx[k].abs() / (0.25 * r[k])).fold(1.0, f64::max);
            (0..3).for_each(|k| x[k] -= dx[k] / cut);
            let now = len(w);
            if (0..3).all(|k| dx[k].abs() < 1e-14 * (r[k] + x[k].abs())) || now < 1e-14 * self.scale && now >= last {
                break;
            }
            last = now;
        }
        (len(gap(x)?) < 1e-11 * self.scale.max(1.0)).then_some(x)
    }
}

/// The mitre between the end of a and the start of b, which share the face on side t.
pub(super) fn joint(s: &Free, q: &Free, t: usize, tol: f64, scale: f64) -> R<[Joint; 2]> {
    let o = 1 - t;
    let x = Two { a: s, b: q, end: [1, 0], t, scale }.contacts([s.own()[1], q.own()[0]]).ok_or_else(|| {
        if dbg_on() {
            let show = |f: &Free, end: usize| {
                let (x, h) = (f.own()[end], f.step(end) * if end == 1 { 1.0 } else { -1.0 });
                eprintln!("  from {x} by {h}: {:?}", [0.0, 1.0, 2.0, 4.0, 8.0, 12.0].map(|k| f.contact(x + k * h, t)));
            };
            show(s, 1);
            show(q, 0);
            eprintln!("  the contacts of two curved blends do not cross");
        }
        NONE
    })?;
    // The one whose contact with its side face comes first: there the other still has some way to go.
    for swap in [false, true] {
        let two = if swap { Two { a: q, b: s, end: [0, 1], t, scale } } else { Two { a: s, b: q, end: [1, 0], t, scale } };
        let x = if swap { [x[1], x[0]] } else { x };
        let at = |j: usize| if t == 0 { j as f64 / M as f64 } else { 1.0 - j as f64 / M as f64 };
        let mut rows: Vec<On> = vec![[x[0], x[1], t as f64]];
        for j in 1..=M {
            let l = rows[j - 1];
            let g = if j == 1 { [l[0], l[1], at(1)] } else { [0, 1, 2].map(|k| 2.0 * l[k] - rows[j - 2][k]) };
            let Some(y) = two.meet(at(j), g).or_else(|| two.meet(at(j), l)) else { break };
            rows.push(y);
        }
        if dbg_on() {
            eprintln!("  a crease from {x:?}, swapped {swap}: {} of {} places, to {:?}", rows.len(), M + 1, rows[rows.len() - 1]);
        }
        if rows.len() <= M {
            continue;
        }
        let end = rows[M];
        let past = if t == 0 { end[2] - 1.0 } else { -end[2] };
        let one = dist(two.a.contact(end[0], o).ok_or(NONE)?, two.b.contact(end[1], o).ok_or(NONE)?) < 10.0 * tol;
        if past > 0.0 && !one {
            continue;
        }
        let f0 = |f: f64| {
            let y = if t == 0 { f } else { 1.0 - f } * M as f64;
            let j = (y.floor().max(0.0) as usize).min(M - 1);
            let (p, q, e) = (rows[j], rows[j + 1], y - j as f64);
            if e == 0.0 { p } else if e == 1.0 { q } else { [0, 1, 2].map(|k| p[k] + e * (q[k] - p[k])) }
        };
        let on = |f: f64| {
            let g = f0(f);
            let y = if f == t as f64 { Some(rows[0]) } else { two.meet(f, g) };
            y.and_then(|y| two.a.point_at(y[0], f)).unwrap_or([f64::NAN; 3])
        };
        let curve = sw::through(&on, tol)?;
        let wide = |r: &mut dyn Iterator<Item = f64>| r.fold([f64::INFINITY, f64::NEG_INFINITY], |a, x| [a[0].min(x), a[1].max(x)]);
        let lt = |x: f64, y: f64| if t == 0 { [x, y] } else { [y, x] };
        let a = Joint { lt: lt(x[0], end[0]), span: wide(&mut rows.iter().map(|r| r[0])), curve: curve.clone(), more: None, wall: None, longer: false, t };
        let mut b = Joint { lt: lt(x[1], end[1]), span: wide(&mut rows.iter().map(|r| r[1])), curve, more: None, wall: None, longer: false, t };
        if !one {
            // On over a's side face.
            let wall = Level::from(two.a.host(o), scale.min(1.0), two.a.contact_uv(end[0], o).ok_or(NONE)?);
            let r = Two::range(two.b, two.end[1]);
            let h = 1e-6 * r;
            let down = |f: f64, near: f64| {
                let v = |x: f64| two.b.point_at(x, f).map_or(f64::NAN, |p| wall.at(p));
                let mut x = near;
                for _ in 0..50 {
                    let dx = v(x) * 2.0 * h / (v(x + h) - v(x - h));
                    if !dx.is_finite() || dx.abs() > 2.0 * r {
                        return f64::NAN;
                    }
                    x -= dx.clamp(-0.25 * r, 0.25 * r);
                    if dx.abs() < 1e-14 * (r + x.abs()) {
                        break;
                    }
                }
                if v(x).abs() < 1e-12 * scale.max(1.0) { x } else { f64::NAN }
            };
            // Where the section runs along the wall at a small angle a step may leap to another place that lies
            // on it: the nearest one then.
            let place = |f: f64, x: f64| two.b.point_at(x, f);
            let down = |f: f64, near: f64| {
                let x = down(f, near);
                let far = match (place(f, x), place(f, near)) { (Some(p), Some(q)) => dist(p, q) > 0.5 * two.b.size(), _ => true };
                if !far || crate::budget::env_on!("BZK_NO_CREASE_NEAREST") {
                    return x;
                }
                let v = |x: f64| place(f, x).map_or(f64::NAN, |p| wall.at(p));
                let near_by = [1.0, -1.0].iter().filter_map(|d| over::root(&v, near, *d, 0.25 * r)).filter(|&y| v(y).abs() < 1e-9 * scale.max(1.0)).min_by(|a, b| (a - near).abs().total_cmp(&(b - near).abs()));
                near_by.filter(|y| !((x - near).abs() <= (y - near).abs())).unwrap_or(x)
            };
            let f = |x: f64| end[2] + (o as f64 - end[2]) * x;
            let mut xs = vec![end[1]];
            for j in 1..=M {
                xs.push(down(f(j as f64 / M as f64), xs[j - 1]));
            }
            if dbg_on() {
                eprintln!("  on over the side face from {:?}: {:?}", end, xs.iter().step_by(8).collect::<Vec<_>>());
            }
            if xs.iter().any(|x| x.is_nan()) {
                return Err(NONE.into());
            }
            let on = |x: f64| {
                let y = x * M as f64;
                let j = (y.floor() as usize).min(M - 1);
                let g = xs[j] + (y - j as f64) * (xs[j + 1] - xs[j]);
                two.b.point_at(down(f(x), g), f(x)).unwrap_or([f64::NAN; 3])
            };
            let more = Some(sw::through(&on, tol)?);
            let w = wide(&mut xs.iter().copied());
            b = Joint { lt: lt(x[1], xs[M]), span: [b.span[0].min(w[0]), b.span[1].max(w[1])], more: more.clone(), wall: Some(two.a.host(o).clone()), longer: true, ..b };
            let a = Joint { more, wall: b.wall.clone(), ..a };
            return Ok(if swap { [b, a] } else { [a, b] });
        }
        return Ok(if swap { [b, a] } else { [a, b] });
    }
    Err(NONE.into())
}

impl Ctx {
    /// Whether the edges of s and q and the faces beside them go on into each other but for a slight turn.
    pub(super) fn nearly_smooth(&self, s: &Seg, q: &Seg) -> bool {
        let g = &self.g;
        let v = s.v[1];
        let (Some(a), Some(b)) = (away(g, s.e, v), away(g, q.e, v)) else { return false };
        let p = g.verts[v].p;
        dot(a, b) < 0.0 && len(cross(a, b)) < 2e-3 && (0..2).all(|i| s.f[i] == q.f[i] || match (out_n(g, s.f[i], p), out_n(g, q.f[i], p)) {
            (Some(m), Some(n)) => dot(m, n) > 0.0 && len(cross(m, n)) < 2e-3,
            _ => false,
        })
    }

    /// The creases at mitres between segments of which one has a changing section.
    pub(super) fn creases(&self, run: &mut [Seg], closed: bool) -> R<()> {
        let n = run.len();
        for k in 0..n {
            let j = (k + 1) % n;
            if (k + 1 == n && !closed) || !run[k].mitre[1] || run[k].free.is_none() && run[j].free.is_none() {
                continue;
            }
            let (s, q) = (&run[k], &run[j]);
            let t = (0..2).find(|&i| s.f[i] == q.f[i] && s.f[1 - i] != q.f[1 - i]).ok_or("blend: two blends at a vertex share no face")?;
            let of = |s: &Seg| match &s.free {
                Some(b) => Ok((**b).clone()),
                None => Free::new(&self.g, &Seg { bent: true, sweep: None, ..s.clone() }, self.scale),
            };
            let (mut a, mut b) = (of(s)?, of(q)?);
            a.go_on(1, 16.0 * self.size);
            b.go_on(0, 16.0 * self.size);
            let [a, b] = joint(&a, &b, t, 0.1 * self.tol, self.scale)?;
            for (k, end, c) in [(k, 1, a), (j, 0, b)] {
                // At its other end it goes on without a turn, or has its crease already.
                let known = run[k].joint[1 - end].is_some() || !run[k].mitre[1 - end] && (closed || [n - 1, 0][end] != k);
                if let Some(f) = run[k].free.as_mut() {
                    f.go_on(end, 16.0 * self.size);
                    f.joint[end] = Some(c.clone());
                    // Before all the others of a long run are worked out.
                    if known {
                        f.apart([0, 1].map(|i| [0, 1].map(|e| f.joint[e].as_ref().map_or(f.t[e], |j| j.lt[i]))))?;
                    }
                }
                run[k].joint[end] = Some(c);
                // The same for one in closed form, by its contact with the common face.
                if let (Seg { free: None, sweep: None, joint: [Some(x), Some(y)], len, .. }, true) = (&run[k], run[k].joint.iter().flatten().all(|j| j.t == t)) {
                    let [x, y] = [x, y].map(|j| run[k].coords(j.curve.0.at(if t == 0 { j.curve.1 } else { j.curve.2 })).0);
                    if !(y - x > 1e-6 * len) || y - x < 10.0 * self.tol {
                        return Err("blend: the ends of a blend meet".into());
                    }
                }
            }
        }
        Ok(())
    }

    /// The mitre between s and q, whose end 0 it is, along their crease: the caps of both. Changes the
    /// third edge and the face the second cut lies in.
    pub(super) fn crease_caps(&mut self, s: &Seg, q: &Seg) -> R<[Cap; 2]> {
        let (Some(js), Some(jq)) = (&s.joint[1], &q.joint[0]) else { return Err(NONE.into()) };
        let v = s.v[1];
        let old = self.g.clone();
        let live = live_edges(&old);
        let t = js.t;
        let o = 1 - t;
        let x = Self::side_edge(&old, &live, v, s.f[o], q.f[o])?;
        if at_vertex(&old, &live, v).len() != 3 {
            return Err("blend: more edges at a joint than its faces".into());
        }
        let ed = &old.edges[x];
        let c = ed.curve.as_ref().ok_or("blend: a side edge has no curve")?;
        let t0 = if ed.v0 == v { ed.t0 } else { ed.t1 };
        let (curve, u0, u1) = &js.curve;
        let ends = [curve.at(*u0), curve.at(*u1)];
        let (pt, pa) = (ends[t], ends[o]);
        let tol = self.tol;
        let onto = |p: P3| {
            let y = c.project(p, Some(t0));
            if dist(c.at(y), p) < 100.0 * tol { Ok(y) } else {
                if dbg_on() {
                    eprintln!("  the crease ends {:e} off edge {x} at {p:?}", dist(c.at(y), p));
                }
                Err("blend: a joint does not lie on the edge between its faces".to_string())
            }
        };
        let vt = self.vert(pt, 0.0);
        let va = self.vert(pa, 0.0);
        let e = self.edge((curve.clone(), *u0, *u1), if t == 0 { vt } else { va }, if t == 0 { va } else { vt });
        let lt = |s: &Seg, j: &Joint, p: [P3; 2]| if s.sweep.is_some() { j.lt } else { p.map(|p| s.coords(p).0) };
        let flat = vec![old.verts[v].p, pt];
        let cap = |s: &Seg, j: &Joint, w: usize, p: P3, cuts: Vec<(usize, bool)>, down: Vec<P3>| Cap {
            v: if t == 0 { [vt, w] } else { [w, vt] },
            a: lt(s, j, if t == 0 { [pt, p] } else { [p, pt] }),
            cuts,
            side: if t == 0 { [flat.clone(), down] } else { [down, flat.clone()] },
            skip: Vec::new(),
            under: Vec::new(),
        };
        let Some((more, m0, m1)) = &js.more else {
            let y = onto(pa)?;
            let off = dist(c.at(y), pa);
            self.g.verts[va].tol = self.g.verts[va].tol.max(1.5 * off);
            self.trim(x, v, y, va)?;
            let down = stretch(ed, v, y);
            return Ok([cap(s, js, va, pa, vec![(e, true)], down.clone()), cap(q, jq, va, pa, vec![(e, true)], down)]);
        };
        let pb = more.at(*m1);
        let y = onto(pb)?;
        let off = dist(c.at(y), pb);
        let vb = self.vert(pb, 1.5 * off);
        self.trim(x, v, y, vb)?;
        // The one that ends first, in whose side face the other goes on.
        let k = usize::from(js.longer);
        let a = [s, q][k];
        let f = a.f[o];
        let e2 = self.edge((more.clone(), *m0, *m1), va, vb);
        let sf = &old.faces[f].surf;
        if !matches!(sf, Surface::Plane(_)) {
            let h = {
                let c = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: vec![], corners: vec![], legs: None, opened: vec![], ..*self };
                c.uv_on(x, f, y)
            };
            // A parameter curve runs with its edge: the hint, known where that ends, is taken along to its start.
            let start = |s: &Surface| (0..=16).fold(h, |h, j| s.invert(more.at(m1 + (m0 - m1) * j as f64 / 16.0), Some(h)));
            let (mut pc, mut dev) = pcurve(more, *m0, *m1, sf, 1e-9 * self.scale, Some(start(sf)));
            if dev > 50.0 * self.tol {
                // Beyond the end of the face's surface: continued as for the blend, with the parameters it has.
                let far = (0..=8).map(|j| dist(old.verts[v].p, more.at(m0 + (m1 - m0) * j as f64 / 8.0))).fold(0.0, f64::max);
                let wide = js.wall.clone().filter(|_| !crate::budget::env_on!("BZK_NO_CREASE_WALL")).unwrap_or_else(|| crate::gextend::surface_to(sf, 1.5 * far, 1e3));
                (pc, dev) = pcurve(more, *m0, *m1, &wide, 1e-9 * self.scale, Some(start(&wide)));
                if dev <= 50.0 * self.tol {
                    self.g.faces[f].surf = wide;
                }
            }
            if dev > 50.0 * self.tol {
                if dbg_on() {
                    eprintln!("  the further curve lies {dev:e} off face {f}, from {pa:?} to {pb:?}");
                }
                return Err("blend: an edge at an end lies off its face".into());
            }
            self.g.edges[e2].tol = self.tol.max(1.5 * dev);
            self.g.edges[e2].pcs.push((f, pc, None));
        }
        let (_, wi, pos, fw) = uses_of(&self.g, a.e).into_iter().find(|u| u.0 == f).ok_or("blend: edge lost")?;
        let after = (fw == a.fwd) == (k == 0);
        self.g.faces[f].wires[wi].insert(if after { pos + 1 } else { pos }, (e2, after));
        self.touched.push(f);
        let down = stretch(ed, v, y);
        let mut over = down.clone();
        over.extend((0..32).map(|j| more.at(m1 + (m0 - m1) * j as f64 / 32.0)));
        over.push(pa);
        let long = if t == 0 { vec![(e, true), (e2, true)] } else { vec![(e2, false), (e, true)] };
        let (ja, jb) = if k == 0 { (js, jq) } else { (jq, js) };
        let ca = cap(a, ja, va, pa, vec![(e, true)], over);
        let cb = cap([q, s][k], jb, vb, pb, long, down);
        Ok(if k == 0 { [ca, cb] } else { [cb, ca] })
    }
}
