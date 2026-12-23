//! A sketch region extruded straight into a general B-rep (planes and cylinders), which the
//! kernel's booleans, blends, mesher and STEP writer take.

use bzk::gbrep::*;
use bzk::geom::*;
use std::f64::consts::TAU;

const TOL: f64 = 1e-7;

/// One segment in profile coordinates. Arcs keep their direction of travel.
#[derive(Clone, Copy)]
pub enum Seg {
    Cubic([P2; 4]),
    Ellipse { c: P2, major: P2, minor: f64, start: f64, sweep: f64 },
    Line { a: [f64; 2], b: [f64; 2] },
    Arc { c: [f64; 2], r: f64, a: [f64; 2], b: [f64; 2], ccw: bool },
    Circle { c: [f64; 2], r: f64 },
}

impl Seg {
    pub fn ellipse(c:P2, major:P2, minor:f64, start:f64, sweep:f64) -> Result<Self,String> {
        if !(minor > TOL && major[0].hypot(major[1]) >= minor && start.is_finite()
            && sweep.abs() > 1e-9 && sweep.abs() <= TAU) {
            return Err("invalid ellipse".into());
        }
        Ok(Self::Ellipse { c, major, minor, start, sweep })
    }

    fn sample(&self, t:f64) -> P2 {
        match *self {
            Self::Cubic(p) => {
                let u=1.0-t;
                std::array::from_fn(|k| u*u*u*p[0][k]+3.0*u*u*t*p[1][k]+3.0*u*t*t*p[2][k]+t*t*t*p[3][k])
            }
            Self::Ellipse{c,major:[x,y],minor,start,sweep} => {
                let (s,q)=(start+t*sweep).sin_cos();
                let w=s*minor/x.hypot(y);
                [c[0]+x*q-y*w,c[1]+y*q+x*w]
            }
            _ => unreachable!(),
        }
    }

    pub fn arc_through(a: [f64; 2], m: [f64; 2], b: [f64; 2]) -> Result<Seg, String> {
        let (ax, ay, bx, by) = (m[0] - a[0], m[1] - a[1], b[0] - a[0], b[1] - a[1]);
        let d = 2.0 * (ax * by - ay * bx);
        if !d.is_finite() || d.abs() < 1e-12 {
            return Err("an arc whose three points lie on a line".into());
        }
        let (la, lb) = (ax * ax + ay * ay, bx * bx + by * by);
        let c = [a[0] + (by * la - ay * lb) / d, a[1] + (ax * lb - bx * la) / d];
        let r = ((a[0] - c[0]).powi(2) + (a[1] - c[1]).powi(2)).sqrt();
        if !r.is_finite() || r <= TOL {
            return Err("invalid arc radius".into());
        }
        // Left turn at the middle point: counter-clockwise.
        let ccw = (m[0] - a[0]) * (b[1] - m[1]) - (m[1] - a[1]) * (b[0] - m[0]) > 0.0;
        Ok(Seg::Arc { c, r, a, b, ccw })
    }
    fn start(&self) -> [f64; 2] {
        match *self {
            Seg::Cubic(_) | Seg::Ellipse{..} => self.sample(0.0),
            Seg::Line { a, .. } | Seg::Arc { a, .. } => a,
            Seg::Circle { c, r } => [c[0] + r, c[1]],
        }
    }
    fn end(&self) -> [f64; 2] {
        match *self {
            Seg::Cubic(_) | Seg::Ellipse{..} => self.sample(1.0),
            Seg::Line { b, .. } | Seg::Arc { b, .. } => b,
            Seg::Circle { c, r } => [c[0] + r, c[1]],
        }
    }
    fn reversed(&self) -> Seg {
        match *self {
            Seg::Line { a, b } => Seg::Line { a: b, b: a },
            Seg::Arc { c, r, a, b, ccw } => Seg::Arc { c, r, a: b, b: a, ccw: !ccw },
            Seg::Cubic(mut p) => { p.reverse(); Seg::Cubic(p) },
            Seg::Ellipse {c,major,minor,start,sweep} => Seg::Ellipse {c,major,minor,start:start+sweep,sweep:-sweep},
            s => s,
        }
    }
}

/// The swept angle of an arc, always positive.
fn sweep(c: [f64; 2], a: [f64; 2], b: [f64; 2], ccw: bool) -> f64 {
    let ta = (a[1] - c[1]).atan2(a[0] - c[0]);
    let tb = (b[1] - c[1]).atan2(b[0] - c[0]);
    let d = if ccw { tb - ta } else { ta - tb };
    let d = d.rem_euclid(TAU);
    if d < 1e-12 { TAU } else { d }
}

fn near(a: [f64; 2], b: [f64; 2]) -> bool {
    (a[0] - b[0]).abs() < 1e-6 && (a[1] - b[1]).abs() < 1e-6
}

/// Chains the segments head to tail, turning any that run the other way.
fn chain(mut segs: Vec<Seg>) -> Result<Vec<Seg>, String> {
    if segs.is_empty() {
        return Err("empty profile loop".into());
    }
    if segs.len() == 1 {
        return match segs[0] {
            Seg::Circle { c, r } if r.is_finite() && r > TOL && c.iter().all(|v| v.is_finite()) => Ok(segs),
            Seg::Ellipse { sweep,.. } if sweep.abs()==TAU => Ok(segs),
            _ => Err("a loop of one open segment".into()),
        };
    }
    if segs.iter().any(|s| matches!(s, Seg::Circle { .. })) {
        return Err("a circle joined to other segments".into());
    }
    let next = segs[1];
    if !near(segs[0].end(), next.start()) && !near(segs[0].end(), next.end()) {
        segs[0] = segs[0].reversed();
    }
    for i in 1..segs.len() {
        let end = segs[i - 1].end();
        if !near(end, segs[i].start()) {
            if !near(end, segs[i].end()) {
                return Err("a profile that does not close".into());
            }
            segs[i] = segs[i].reversed();
        }
    }
    if !near(segs[segs.len() - 1].end(), segs[0].start()) {
        return Err("a profile that does not close".into());
    }
    Ok(segs)
}

// Twice the signed area between an arc and its chord, on the unit circle.
fn arc_excess(t: f64) -> f64 {
    if t.abs() < 0.01 {
        let q = t * t;
        t * q * (1.0 / 6.0 - q * (1.0 / 120.0 - q / 5040.0))
    } else {
        t - t.sin()
    }
}

/// Signed area: positive when the loop runs counter-clockwise.
fn area(segs: &[Seg]) -> f64 {
    if let [Seg::Circle { r, .. }] = segs {
        return std::f64::consts::PI * r * r;
    }
    if let [Seg::Ellipse { major, minor, sweep, .. }] = segs {
        return 0.5 * sweep * major[0].hypot(major[1]) * minor;
    }
    // Translate before forming products to preserve narrow rims far from the origin.
    let delta = |a: P2, b: P2| [a[0] - b[0], a[1] - b[1]];
    let det = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
    let origin = segs[0].start();
    0.5 * segs.iter().map(|s| {
        let chord = det(delta(s.start(), origin), delta(s.end(), origin));
        chord + match *s {
            Seg::Line { .. } => 0.0,
            Seg::Arc { c, r, a, b, ccw } => {
                let t = sweep(c, a, b, ccw);
                r * r * arc_excess(if ccw { t } else { -t })
            }
            Seg::Ellipse { major, minor, sweep, .. } => {
                major[0].hypot(major[1]) * minor * arc_excess(sweep)
            }
            Seg::Cubic([a, b, c, d]) => {
                // Integrate det(B(t) - a, B'(t)) in the cubic Bernstein basis.
                let (u, v, w) = (delta(b, a), delta(c, a), delta(d, a));
                0.3 * (det(u, v) + det(u, w) + 2.0 * det(v, w))
            }
            Seg::Circle { .. } => unreachable!("a circle is a complete loop"),
        }
    }).sum::<f64>()
}

struct Builder {
    g: GBrep,
    o: P3,
    x: P3,
    y: P3,
    n: P3,
    h: f64,
}

impl Builder {
    fn at(&self, q: [f64; 2]) -> P3 {
        add(self.o, add(mul(self.x, q[0]), mul(self.y, q[1])))
    }
    fn vert(&mut self, p: P3) -> usize {
        self.g.verts.push(GVert { p, tol: TOL });
        self.g.verts.len() - 1
    }
    fn edge(&mut self, curve: Curve, t0: f64, t1: f64, v0: usize, v1: usize) -> usize {
        self.g.edges.push(GEdge { curve: Some(curve), t0, t1, v0, v1, tol: TOL, pcs: Vec::new() });
        self.g.edges.len() - 1
    }
    fn line(&mut self, v0: usize, v1: usize) -> usize {
        let (p, q) = (self.g.verts[v0].p, self.g.verts[v1].p);
        self.edge(Curve::Line { p, d: unit(sub(q, p)) }, 0.0, dist(p, q), v0, v1)
    }
    fn round_wall(&mut self, c: P2, r: f64, end: f64, hole: bool) -> (usize, usize) {
        let ax = Ax::new(self.at(c), self.n, Some(self.x));
        let at = Ax { o: madd(ax.o, self.n, self.h), ..ax };
        let vb = self.vert(madd(ax.o, ax.x, r));
        let vt = self.vert(madd(at.o, at.x, end));
        let bottom = self.edge(Curve::Circle { ax, r }, 0., TAU, vb, vb);
        let top = self.edge(Curve::Circle { ax: at, r: end }, 0., TAU, vt, vt);
        let seam = self.line(vb, vt);
        let wall = if r == end {
            Surface::Cyl(ax, r)
        } else {
            Surface::Cone(ax, r, (end - r).atan2(self.h))
        };
        let f = self.face(wall, hole, vec![vec![(bottom, true), (seam, true), (top, false), (seam, false)]]);
        self.pc(bottom, f, [0., 0.], [1., 0.]);
        self.pc(top, f, [0., self.h.hypot(end - r)], [1., 0.]);
        let side = |u| PCurve::Line { o: [u, 0.], d: [0., 1.] };
        self.g.edges[seam].pcs.push((f, side(TAU), Some(side(0.))));
        (bottom, top)
    }
    fn face(&mut self, surf: Surface, rev: bool, wires: Vec<Vec<(usize, bool)>>) -> usize {
        self.g.faces.push(GFace { surf, rev, wires, tol: TOL });
        self.g.faces.len() - 1
    }
    fn pc(&mut self, e: usize, f: usize, a: [f64; 2], d: [f64; 2]) {
        self.g.edges[e].pcs.push((f, PCurve::Line { o: a, d }, None));
    }
}

/// All radii vary linearly, so the two cap clearances bound the entire pull.
pub(super) fn draft(frame: Ax, distance: f64, angle: f64, loops: Vec<Vec<Seg>>) -> Result<GBrep, String> {
    if loops.len() > 1 && loops.iter().all(|p| p.len() >= 3 && p.iter().all(|s| matches!(s, Seg::Line { .. }))) {
        let mut paths = loops.into_iter().map(chain).collect::<Result<Vec<_>, _>>()?;
        let outer = (0..paths.len()).max_by(|&i, &j| {
            area(&paths[i]).abs().total_cmp(&area(&paths[j]).abs())
        }).unwrap();
        let prism = |path| extrude(frame.o, frame.z, frame.x, distance, vec![path]);
        let body = prism(paths.swap_remove(outer))?;
        let holes = paths.into_iter().map(prism).collect::<Result<Vec<_>, _>>()?;
        return bzk::gplane::taper_frame(&body, &holes, mul(frame.z, distance.signum()), angle);
    }
    let mut rings = Vec::new();
    let mut polygon = None;
    for path in loops {
        let &[Seg::Circle { c, r }] = path.as_slice() else {
            if polygon.is_some() || path.len() < 3 || !path.iter().all(|s| matches!(s, Seg::Line { .. })) {
                return Err("expected circular loops or one convex polygon with circular holes".into());
            }
            polygon = Some(path);
            continue;
        };
        if !c.iter().all(|v| v.is_finite()) || !r.is_finite() || r <= TOL {
            return Err("invalid circular boundary".into());
        }
        rings.push((c, r));
    }
    rings.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut b = Builder {
        g: GBrep::default(), o: frame.o, x: frame.x, y: frame.y,
        n: mul(frame.z, distance.signum()), h: distance.abs(),
    };
    let inset = b.h * angle.tan();
    let mut caps = None;
    if let Some(path) = polygon {
        let prism = extrude(frame.o, frame.z, frame.x, distance, vec![path])?;
        b.g = bzk::gplane::taper(&prism, b.n, angle)?;
        if rings.is_empty() {
            return Ok(b.g);
        }
        let mut start = None;
        let mut finish = None;
        for (id, face) in b.g.faces.iter().enumerate() {
            let Surface::Plane(ax) = face.surf else { return Err("expected planar wall".into()) };
            let normal = if face.rev { mul(ax.z, -1.) } else { ax.z };
            let radial = len(cross(normal, b.n));
            if radial < 1e-12 {
                if dot(normal, b.n) < 0. { start = Some(id); } else { finish = Some(id); }
                continue;
            }
            // The support of a circular rim along the wall normal is r times
            // the length of that normal projected into the sketch plane.
            for &(c, r) in &rings {
                let centre = b.at(c);
                let gap = dot(normal, sub(ax.o, centre)) - r * radial;
                let top = gap - b.h * dot(normal, b.n) - inset * radial;
                if !gap.is_finite() || !top.is_finite() || gap <= TOL || top <= TOL {
                    return Err("bore reaches a drafted wall".into());
                }
            }
        }
        caps = Some((start.ok_or("missing base")?, finish.ok_or("missing end")?));
    } else if rings.is_empty() {
        return Err("empty draft profile".into());
    }
    let (mut lower, mut upper) = (Vec::new(), Vec::new());
    let first_wall = b.g.faces.len();
    for (i, &(c, r)) in rings.iter().enumerate() {
        let hole = caps.is_some() || i != 0;
        let end = if hole { r + inset } else { r - inset };
        if !end.is_finite() || end <= TOL {
            return Err("taper collapses a circular boundary".into());
        }
        for (j, &(p, s)) in rings[..i].iter().enumerate() {
            let d = (c[0] - p[0]).hypot(c[1] - p[1]);
            let gap = if caps.is_none() && j == 0 { s - r - d } else { d - s - r };
            if gap <= TOL || gap - 2. * inset <= TOL {
                return Err("taper intersects another boundary".into());
            }
        }
        let (bottom, top) = b.round_wall(c, r, end, hole);
        lower.push(vec![(bottom, hole)]);
        upper.push(vec![(top, !hole)]);
    }
    if let Some((start, finish)) = caps {
        b.g.faces[start].wires.extend(lower);
        b.g.faces[finish].wires.extend(upper);
        b.g.shells[0].extend(first_wall..b.g.faces.len());
        b.g.fix_tolerances();
        return Ok(b.g);
    }
    Ok(capped(b, lower, upper))
}

mod boundaries;

/// Extrudes the loops along `normal` by `distance` (either sign). `x` is the profile's +X.
pub fn extrude(origin: P3, normal: P3, x: P3, distance: f64, loops: Vec<Vec<Seg>>) -> Result<GBrep, String> {
    if !distance.is_finite() || !origin.iter().all(|v| v.is_finite()) {
        return Err("invalid extrusion origin or height".into());
    }
    if distance.abs() < 1e-9 {
        return Err("an extrude of no height".into());
    }
    if loops.is_empty() {
        return Err("an empty profile".into());
    }
    let n = super::transform::axis(normal)?;
    let x = super::transform::axis(sub(x, mul(n, dot(x, n))))?;
    let y = cross(n, x);
    // Always built upward from the lower cap.
    let origin = if distance < 0.0 { add(origin, mul(n, distance)) } else { origin };
    let h = distance.abs();

    let mut loops: Vec<Vec<Seg>> = loops.into_iter().map(chain).collect::<Result<_, _>>()?;
    let areas: Vec<f64> = loops.iter().map(|l| area(l)).collect();
    if !areas.iter().all(|a| a.is_finite()) {
        return Err("non-finite loop area".into());
    }
    if areas.iter().any(|a| a.abs() <= TOL * TOL) {
        return Err("profile loop has no usable area".into());
    }
    let outer = (0..loops.len()).max_by(|&i, &j| areas[i].abs().total_cmp(&areas[j].abs())).unwrap();
    for (i, l) in loops.iter_mut().enumerate() {
        // Outer counter-clockwise, holes clockwise: the material is always on the left.
        let want_ccw = i == outer;
        let is_circle = matches!(l[0], Seg::Circle { .. });
        if !is_circle && (areas[i] > 0.0) != want_ccw {
            l.reverse();
            for s in l.iter_mut() {
                *s = s.reversed();
            }
        }
    }
    loops.swap(0, outer);
    boundaries::check(&loops)?;

    let mut b = Builder { g: GBrep::default(), o: origin, x, y, n, h };
    let up = mul(n, h);
    // The wires of the two caps, gathered loop by loop.
    let mut top_wires = Vec::new();
    let mut bottom_wires = Vec::new();
    for (li, l) in loops.iter().enumerate() {
        let hole = li > 0;
        if let Seg::Circle { c, r } = l[0] {
            let (bottom, top) = b.round_wall(c, r, r, hole);
            top_wires.push(vec![(top, !hole)]);
            bottom_wires.push(vec![(bottom, hole)]);
            continue;
        }
        let m = l.len();
        for (i, segment) in l.iter().enumerate() {
            match *segment {
                Seg::Line { a, .. } => {
                    // The builder joins consecutive starts after chaining.
                    let b = l[(i + 1) % m].start();
                    let length = (a[0] - b[0]).hypot(a[1] - b[1]);
                    if !length.is_finite() || length <= TOL {
                        return Err("collapsed profile edge".into());
                    }
                }
                Seg::Cubic(p) if p[1..].iter().all(|q| {
                    (q[0] - p[0][0]).hypot(q[1] - p[0][1]) <= TOL
                }) => return Err("collapsed spline".into()),
                _ => {}
            }
        }
        let lower: Vec<usize> = l.iter().map(|s| { let p = b.at(s.start()); b.vert(p) }).collect();
        let upper: Vec<usize> = lower.clone().iter().map(|&v| { let p = add(b.g.verts[v].p, up); b.vert(p) }).collect();
        let rise: Vec<usize> = (0..m).map(|k| b.line(lower[k], upper[k])).collect();
        let mut bottom = Vec::new();
        let mut top = Vec::new();
        for (k, s) in l.iter().enumerate() {
            let j = (k + 1) % m;
            match *s {
                Seg::Line { .. } => {
                    let eb = b.line(lower[k], lower[j]);
                    let et = b.line(upper[k], upper[j]);
                    let a = b.g.verts[lower[k]].p;
                    let t = unit(sub(b.g.verts[lower[j]].p, a));
                    b.face(
                        Surface::Plane(Ax::new(a, unit(cross(t, b.n)), Some(t))),
                        false,
                        vec![vec![(eb, true), (rise[j], true), (et, false), (rise[k], false)]],
                    );
                    bottom.push((eb, true));
                    top.push((et, true));
                }
                Seg::Arc { c, r, a, b: end, ccw } => {
                    let w = sweep(c, a, end, ccw);
                    let cb = b.at(c);
                    // The arc's curve runs counter-clockwise; travelling clockwise uses it backwards.
                    let (from, to, first) = if ccw { (k, j, a) } else { (j, k, end) };
                    let xe = unit(sub(b.at(first), cb));
                    let ax = Ax::new(cb, b.n, Some(xe));
                    let at = Ax { o: add(cb, up), ..ax };
                    let eb = b.edge(Curve::Circle { ax, r }, 0.0, w, lower[from], lower[to]);
                    let et = b.edge(Curve::Circle { ax: at, r }, 0.0, w, upper[from], upper[to]);
                    let f = b.face(
                        Surface::Cyl(ax, r),
                        !ccw,
                        vec![vec![(eb, true), (rise[to], true), (et, false), (rise[from], false)]],
                    );
                    b.pc(eb, f, [0.0, 0.0], [1.0, 0.0]);
                    b.pc(et, f, [0.0, h], [1.0, 0.0]);
                    b.pc(rise[to], f, [w, 0.0], [0.0, 1.0]);
                    b.pc(rise[from], f, [0.0, 0.0], [0.0, 1.0]);
                    bottom.push((eb, ccw));
                    top.push((et, ccw));
                }
                Seg::Cubic(_) | Seg::Ellipse{..} => {
                    let (curve,t0,t1,fw) = match *s {
                        Seg::Cubic(p) => {
                            let points=p.map(|q| b.at(q));
                            let spline=Nurbs::new(3,&points,None,&[0.0,1.0],&[4,4]);
                            (Curve::Nurbs(Box::new(spline)),0.0,1.0,true)
                        }
                        Seg::Ellipse{c,major,minor,start,sweep} => {
                            let ax=Ax::new(b.at(c),n,Some(sub(b.at(major),b.o)));
                            let curve=Curve::Ellipse{ax,a:major[0].hypot(major[1]),b:minor};
                            (curve,start.min(start+sweep),start.max(start+sweep),sweep>0.0)
                        }
                        _ => unreachable!(),
                    };
                    let upper_curve=curve.moved(&Motion{pt:&|p| add(p,up),dir:&|d| d});
                    let (from,to)=if fw {(k,j)}else{(j,k)};
                    let eb=b.edge(curve.clone(),t0,t1,lower[from],lower[to]);
                    let et=b.edge(upper_curve,t0,t1,upper[from],upper[to]);
                    let f=b.face(Surface::Extrusion(Box::new(curve),n),!fw,
                        vec![vec![(eb,true),(rise[to],true),(et,false),(rise[from],false)]]);
                    b.pc(eb,f,[0.0,0.0],[1.0,0.0]);
                    b.pc(et,f,[0.0,h],[1.0,0.0]);
                    if from==to {
                        let seam=|u| PCurve::Line{o:[u,0.0],d:[0.0,1.0]};
                        b.g.edges[rise[to]].pcs.push((f,seam(t1),Some(seam(t0))));
                    } else {
                        b.pc(rise[to],f,[t1,0.0],[0.0,1.0]);
                        b.pc(rise[from],f,[t0,0.0],[0.0,1.0]);
                    }
                    bottom.push((eb,fw));
                    top.push((et,fw));
                }
                Seg::Circle { .. } => unreachable!("circles are loops of their own"),
            }
        }
        top_wires.push(top);
        bottom_wires.push(bottom.into_iter().rev().map(|(e, fw)| (e, !fw)).collect());
    }
    // Bound the lever arm in planar area and moment calculations. Keep the
    // sketch frame unless products of local coordinates risk losing more
    // than 1e-10 of the outer area to rounding.
    let anchor = b.g.verts[0].p;
    let offset = sub(anchor, b.o);
    if dot(offset, offset) * f64::EPSILON > areas[outer].abs() * 1e-10 {
        b.o = anchor;
    }
    Ok(capped(b, bottom_wires, top_wires))
}

fn capped(mut b: Builder, bottom_wires: Vec<Vec<(usize, bool)>>, top_wires: Vec<Vec<(usize, bool)>>) -> GBrep {
    let up = mul(b.n, b.h);
    // Rise edges bordering a cylinder and a plane carry their line only on the cylinder.
    let down = mul(b.n, -1.0);
    let (ox, o) = (b.x, b.o);
    b.face(Surface::Plane(Ax::new(o, down, Some(ox))), false, bottom_wires);
    b.face(Surface::Plane(Ax::new(add(o, up), b.n, Some(ox))), false, top_wires);
    let mut g = b.g;
    g.shells.push((0..g.faces.len()).collect());
    g.solids.push(vec![0]);
    g.fix_tolerances();
    g
}

/// Reuse the sketch sweep with the face's oriented boundary in its own plane.
pub fn pull(g: &GBrep, f: usize, distance: f64) -> Result<GBrep, String> {
    let face = &g.faces[f];
    let Surface::Plane(ax) = &face.surf else { return Err("that face is not flat".into()) };
    if !distance.is_finite() {
        return Err("invalid distance".into());
    }
    let n = if face.rev { mul(ax.z, -1.0) } else { ax.z };
    let y = cross(n, ax.x);
    let local = |p: P3| {
        let q = sub(p, ax.o);
        [dot(q, ax.x), dot(q, y)]
    };
    let mut loops = Vec::new();
    for wire in &face.wires {
        let mut segments = Vec::new();
        for &(id, forward) in wire {
            let e = &g.edges[id];
            let (p, q) = (g.verts[e.v0].p, g.verts[e.v1].p);
            if [p, q].iter().any(|&v| dot(sub(v, ax.o), n).abs() > TOL) {
                return Err("edge off the face plane".into());
            }
            let (a, b) = (local(p), local(q));
            let seg = match &e.curve {
                Some(Curve::Line { .. }) => Seg::Line { a, b },
                Some(Curve::Circle { ax: circle, r }) if len(cross(circle.z, n)) * r <= TOL => {
                    let c = local(circle.o);
                    if e.v0 == e.v1 && (e.t1 - e.t0 - TAU).abs() < 1e-10 {
                        Seg::Circle { c, r: *r }
                    } else if e.t1 > e.t0 && e.t1 < e.t0 + TAU && !near(a, b) {
                        Seg::Arc { c, r: *r, a, b, ccw: dot(circle.z, n) > 0.0 }
                    } else {
                        return Err("ambiguous arc on face".into());
                    }
                }
                _ => return Err("face boundary needs lines or circular arcs".into()),
            };
            segments.push(if forward { seg } else { seg.reversed() });
        }
        loops.push(segments);
    }
    extrude(ax.o, n, ax.x, distance, loops)
}

/// A straight, flat-sided prism can grow without leaving seams on its walls.
pub fn extend(g: &GBrep, f: usize, distance: f64) -> Result<GBrep, String> {
    let unsupported = "cannot merge these walls";
    let face = &g.faces[f];
    let Surface::Plane(ax) = &face.surf else { return Err(unsupported.into()) };
    let n = if face.rev { mul(ax.z, -1.0) } else { ax.z };
    if g.solids.len() != 1 || g.shells.len() != 1 || distance <= 0.0 ||
        g.edges.iter().any(|e| !matches!(e.curve, Some(Curve::Line { .. }))) {
        return Err(unsupported.into());
    }
    let mut bottom = None;
    for (i, other) in g.faces.iter().enumerate() {
        if i == f { continue; }
        let Surface::Plane(a) = &other.surf else { return Err(unsupported.into()) };
        if dot(a.z,n).abs() < 1e-12 { continue; }
        let depth = dot(sub(ax.o,a.o),n);
        if bottom.is_some() || len(cross(a.z,n)) > 1e-12 || depth <= TOL {
            return Err(unsupported.into());
        }
        bottom = Some((i,depth));
    }
    let (_, depth) = bottom.ok_or(unsupported)?;
    if g.verts.iter().any(|v| {
        let d = dot(sub(ax.o,v.p),n);
        d.abs().min((d-depth).abs()) > TOL
    }) {
        return Err(unsupported.into());
    }
    // Keep the topology and face indices. Only the cap vertices move.
    let mut result = g.clone();
    for v in &mut result.verts {
        if dot(sub(ax.o, v.p), n).abs() <= TOL {
            v.p = madd(v.p, n, distance);
        }
    }
    result.faces[f].surf = Surface::Plane(Ax { o: madd(ax.o, n, distance), ..*ax });
    for e in &mut result.edges {
        let (p, q) = (result.verts[e.v0].p, result.verts[e.v1].p);
        e.t0 = 0.0;
        e.t1 = dist(p, q);
        if e.t1 <= TOL { return Err(unsupported.into()); }
        e.curve = Some(Curve::Line { p, d: unit(sub(q, p)) });
        e.pcs.clear();
    }
    Ok(result)
}

#[test]
fn signed_curve_areas_are_independent_of_sampling() {
    let a = [0., 0.];
    let b = [3., 0.];
    // x = 3t, y = 12t(1-t).
    let arch = Seg::Cubic([a, [1., 4.], [2., 4.], b]);
    let oval = Seg::ellipse([0., 0.], [3., 4.], 2., 0., TAU / 2.).unwrap();
    let arc = Seg::arc_through([5., 0.], [0., 5.], [-5., 0.]).unwrap();
    for (s, expected) in [(arch, -6.), (oval, 2.5 * TAU), (arc, 6.25 * TAU)] {
        let chord = Seg::Line { a: s.end(), b: s.start() };
        assert!((area(&[s, chord]) - expected).abs() < 1e-12);
        assert!((area(&[chord.reversed(), s.reversed()]) + expected).abs() < 1e-12);
    }
}
