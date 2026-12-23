//! Checks for a single material region bounded by straight, elliptical or circular loops.
use super::{P2, Seg, TOL};

fn distance(p: P2, a: P2, b: P2) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let (x, y) = (p[0] - a[0], p[1] - a[1]);
    let t = ((x * dx + y * dy) / (dx * dx + dy * dy)).clamp(0., 1.);
    (x - t * dx).hypot(y - t * dy)
}

fn side(a: P2, b: P2, p: P2) -> f64 {
    (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
}

struct Edge {
    path: usize,
    index: usize,
    a: P2,
    b: P2,
}

impl Edge {
    fn left(&self) -> f64 {
        self.a[0].min(self.b[0])
    }
    fn meets(&self, other: &Self) -> bool {
        let (a, b, c, d) = (self.a, self.b, other.a, other.b);
        if a[1].max(b[1]) + TOL < c[1].min(d[1]) || c[1].max(d[1]) + TOL < a[1].min(b[1]) {
            return false;
        }
        let straddles = |a, b, c, d| (side(a, b, c) > 0.) != (side(a, b, d) > 0.);
        (straddles(a, b, c, d) && straddles(c, d, a, b))
            || distance(a, c, d) <= TOL
            || distance(b, c, d) <= TOL
            || distance(c, a, b) <= TOL
            || distance(d, a, b) <= TOL
    }
}

fn check_polygons(loops: &[Vec<Seg>]) -> Result<(), String> {
    let mut edges = Vec::new();
    let mut polygons = Vec::new();
    for (path, wire) in loops.iter().enumerate() {
        if !wire.iter().all(|s| matches!(s, Seg::Line { .. })) {
            continue;
        }
        let n = wire.len();
        if n < 3 {
            return Err("polygon needs three edges".into());
        }
        polygons.push(path);
        for index in 0..n {
            // Use the same vertices as the solid builder, including chained endpoints.
            let a = wire[index].start();
            let b = wire[(index + 1) % n].start();
            let c = wire[(index + 2) % n].start();
            let length = (a[0] - b[0]).hypot(a[1] - b[1]);
            if !length.is_finite() || length <= TOL {
                return Err("invalid polygon edge".into());
            }
            if distance(a, b, c) <= TOL || distance(c, a, b) <= TOL {
                return Err("polygon folds back along an edge".into());
            }
            edges.push(Edge { path, index, a, b });
        }
    }
    edges.sort_unstable_by(|a, b| a.left().total_cmp(&b.left()));
    for (i, e) in edges.iter().enumerate() {
        for other in &edges[i + 1..] {
            if other.left() > e.a[0].max(e.b[0]) + TOL {
                break;
            }
            if e.path == other.path {
                let delta = e.index.abs_diff(other.index);
                if delta == 1 || delta + 1 == loops[e.path].len() {
                    continue;
                }
            }
            if e.meets(other) {
                return Err("polygon edges intersect or touch".into());
            }
        }
    }
    // With no boundary intersections, one vertex determines containment.
    for &hole in polygons.iter().filter(|&&id| id != 0) {
        for &path in &polygons {
            if hole != path
                && disk_in_polygon(loops[hole][0].start(), 0., &loops[path])? != (path == 0)
            {
                return Err("polygonal opening outside the material".into());
            }
        }
    }
    check_polygon_rims(loops, &polygons)
}

// A ray crossing gives containment even at a concave corner. Clamp the
// projection to each finite edge when checking clearance to the rim.
fn disk_in_polygon(c: P2, r: f64, polygon: &[Seg]) -> Result<bool, String> {
    contains_disk(c, r, polygon, |p| p, TOL)
}

fn contains_disk(
    c: P2,
    r: f64,
    polygon: &[Seg],
    local: impl Fn(P2) -> P2,
    margin: f64,
) -> Result<bool, String> {
    let mut inside = false;
    for (i, segment) in polygon.iter().enumerate() {
        let a = local(segment.start());
        let b = local(polygon[(i + 1) % polygon.len()].start());
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let (x, y) = (c[0] - a[0], c[1] - a[1]);
        let gap = distance(c, a, b) - r;
        if !gap.is_finite() || gap <= margin {
            return Err("opening reaches a polygon edge".into());
        }
        if (a[1] > c[1]) != (b[1] > c[1]) && x < (y / dy) * dx {
            inside = !inside;
        }
    }
    Ok(inside)
}

// Linear interpolation on a parameter interval of width h deviates by
// at most h² max |P''| / 8. A cubic's second derivative is linear.
fn chord_bound(curve: &Seg) -> f64 {
    match curve {
        Seg::Ellipse { major, sweep, .. } => major[0].hypot(major[1]) * sweep * sweep / 8.,
        Seg::Cubic(p) => {
            let second = |q: &[P2]| {
                let d = |i: usize| (q[2][i] - q[1][i]) - (q[1][i] - q[0][i]);
                d(0).hypot(d(1))
            };
            0.75 * second(p).max(second(&p[1..]))
        }
        Seg::Line { .. } => 0.,
        _ => unreachable!(),
    }
}

// A chord has the same crossing parity as the arc if the entire strip
// between them misses the disk. Otherwise refine only the uncertain span.
fn check_round_path(
    path: &[Seg],
    centre: P2,
    radius: f64,
    enclosing: bool,
    project: impl Fn(P2) -> P2,
) -> Result<bool, String> {
    check_path(path, centre, enclosing, project, |a, b| {
        let (ra, rb) = (a[0].hypot(a[1]), b[0].hypot(b[1]));
        if !ra.is_finite()
            || !rb.is_finite()
            || if enclosing {
                ra.max(rb) + TOL >= radius
            } else {
                ra.min(rb) <= radius + TOL
            }
        {
            return Err("profile reaches a conic boundary".into());
        }
        let clearance = if enclosing {
            radius - ra.max(rb)
        } else {
            distance([0., 0.], a, b) - radius
        };
        Ok(clearance)
    })
}

struct Trim {
    start: P2,
    end: P2,
    curve: Seg,
    bound: f64,
    mismatch: f64,
}

fn trim(path: &[Seg], i: usize, centre: P2) -> Result<Trim, String> {
    let relative = |p: P2| [p[0] - centre[0], p[1] - centre[1]];
    let segment = &path[i];
    let start = relative(segment.start());
    let end = relative(path[(i + 1) % path.len()].start());
    let curve = match *segment {
        Seg::Line { .. } => *segment,
        Seg::Arc { c, r, a, b, ccw } => Seg::Ellipse {
            c: relative(c),
            major: [r, 0.],
            minor: r,
            start: (a[1] - c[1]).atan2(a[0] - c[0]),
            sweep: super::sweep(c, a, b, ccw) * if ccw { 1. } else { -1. },
        },
        Seg::Ellipse {
            c,
            major,
            minor,
            start,
            sweep,
        } => Seg::Ellipse {
            c: relative(c),
            major,
            minor,
            start,
            sweep,
        },
        Seg::Cubic(p) => Seg::Cubic(p.map(relative)),
        Seg::Circle { .. } => return Err("unexpected complete circle".into()),
    };
    let bound = chord_bound(&curve);
    // Chaining may join endpoints that differ within sketch tolerance.
    let mismatch = if matches!(curve, Seg::Line { .. }) {
        0.
    } else {
        let gap = |p: P2, q: P2| (p[0] - q[0]).hypot(p[1] - q[1]);
        gap(start, curve.sample(0.)).max(gap(end, curve.sample(1.)))
    };
    if !bound.is_finite() || !mismatch.is_finite() {
        return Err("invalid curved rim".into());
    }
    Ok(Trim {
        start,
        end,
        curve,
        bound,
        mismatch,
    })
}

// A chord and its curve have the same crossing parity about the origin
// once the entire error strip is clear of the other boundary.
fn check_path(
    path: &[Seg],
    centre: P2,
    enclosing: bool,
    project: impl Fn(P2) -> P2,
    clearance_to_rim: impl Fn(P2, P2) -> Result<f64, String>,
) -> Result<bool, String> {
    let mut inside = false;
    let mut budget = 8192;
    for i in 0..path.len() {
        let Trim {
            start,
            end,
            curve,
            bound,
            mismatch,
        } = trim(path, i, centre)?;
        let mut stack = Vec::new();
        let mut span = (0., 1., project(start), project(end));
        loop {
            let (lo, hi, a, b) = span;
            let clearance = clearance_to_rim(a, b)?;
            let mid = 0.5 * (lo + hi);
            let error = bound * (hi - lo) * (hi - lo) + mismatch;
            if error > 0. && clearance <= TOL + error {
                let p = project(curve.sample(mid));
                if budget == 0 || mid == lo || mid == hi {
                    return Err("unresolved profile clearance".into());
                }
                budget -= 1;
                stack.push((mid, hi, p, b));
                span = (lo, mid, a, p);
                continue;
            }
            if !clearance.is_finite() || clearance <= TOL {
                return Err("profile crosses another boundary".into());
            }
            if !enclosing
                && (a[1] > 0.) != (b[1] > 0.)
                && -a[0] < -a[1] / (b[1] - a[1]) * (b[0] - a[0])
            {
                inside = !inside;
            }
            let Some(next) = stack.pop() else { break };
            span = next;
        }
    }
    Ok(inside)
}

// A crossing has zero clearance. Otherwise a closest pair contains
// an endpoint of at least one of the two finite segments.
fn chord_gap(a: P2, b: P2, c: P2, d: P2) -> f64 {
    let straddles = |a, b, c, d| (side(a, b, c) > 0.) != (side(a, b, d) > 0.);
    if straddles(a, b, c, d) && straddles(c, d, a, b) {
        return 0.;
    }
    distance(a, c, d)
        .min(distance(b, c, d))
        .min(distance(c, a, b))
        .min(distance(d, a, b))
}

#[derive(Clone, Copy)]
struct Span<'a> {
    trim: &'a Trim,
    a: P2,
    b: P2,
    lo: f64,
    hi: f64,
}

impl<'a> Span<'a> {
    fn full(trim: &'a Trim) -> Self {
        Self {
            trim,
            a: trim.start,
            b: trim.end,
            lo: 0.,
            hi: 1.,
        }
    }

    fn error(self) -> f64 {
        self.trim.bound * (self.hi - self.lo).powi(2) + self.trim.mismatch
    }

    fn split(self) -> Result<(Self, Self), String> {
        let t = (self.lo + self.hi) * 0.5;
        if t == self.lo || t == self.hi || matches!(self.trim.curve, Seg::Line { .. }) {
            return Err("unresolved curved boundary contact".into());
        }
        let p = self.trim.curve.sample(t);
        Ok((
            Self {
                b: p,
                hi: t,
                ..self
            },
            Self {
                a: p,
                lo: t,
                ..self
            },
        ))
    }
}

fn separate<'a>(
    x: &'a Trim,
    y: &'a Trim,
    pending: &mut Vec<(Span<'a>, Span<'a>)>,
    budget: &mut usize,
) -> Result<(), String> {
    pending.push((Span::full(x), Span::full(y)));
    while let Some((p, q)) = pending.pop() {
        let gap = chord_gap(p.a, p.b, q.a, q.b);
        let (u, v) = (p.error(), q.error());
        if gap.is_finite() && gap > TOL + u + v {
            continue;
        }
        if !gap.is_finite() || *budget == 0 || u + v <= TOL * 0.01 {
            return Err("touching or unresolved curved boundaries".into());
        }
        *budget -= 1;
        // Subdivide the less accurate chord first.
        let ((left, right), other) = if u >= v {
            (p.split()?, q)
        } else {
            (q.split()?, p)
        };
        pending.push((left, other));
        pending.push((right, other));
    }
    Ok(())
}

// Only neighbouring edges share a vertex in a simple loop. Sweep
// conservative x intervals to avoid comparing every glyph edge pair.
fn check_nonadjacent(path: &[Trim]) -> Result<(), String> {
    if path.len() < 4 {
        return Ok(());
    }
    let mut intervals: Vec<_> = path
        .iter()
        .enumerate()
        .map(|(i, t)| {
            let margin = t.bound + t.mismatch + TOL;
            (
                t.start[0].min(t.end[0]) - margin,
                t.start[0].max(t.end[0]) + margin,
                i,
            )
        })
        .collect();
    intervals.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let mut pending = Vec::new();
    let mut budget = 8192;
    for (k, &(_, right, i)) in intervals.iter().enumerate() {
        for &(left, _, j) in &intervals[k + 1..] {
            if left > right {
                break;
            }
            let delta = i.abs_diff(j);
            if delta != 1 && delta + 1 != path.len() {
                separate(&path[i], &path[j], &mut pending, &mut budget)?;
            }
        }
    }
    Ok(())
}

fn check_curve_pairs(loops: &[Vec<Seg>]) -> Result<(), String> {
    let paths: Vec<_> = loops
        .iter()
        .enumerate()
        .filter(|(_, path)| path.len() > 1 && path.iter().any(|s| !matches!(s, Seg::Line { .. })))
        .collect();
    if paths.is_empty() || (paths.len() == 1 && paths[0].1.len() < 4) {
        return Ok(());
    }
    let origin = paths[0].1[0].start();
    let trims = paths
        .iter()
        .map(|(_, path)| {
            (0..path.len())
                .map(|i| trim(path, i, origin))
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    for path in &trims {
        check_nonadjacent(path)?;
    }
    let mut pending = Vec::new();
    for (i, &(_, a)) in paths.iter().enumerate() {
        for (j, &(_, b)) in paths[..i].iter().enumerate() {
            let mut budget = 8192;
            for x in &trims[i] {
                for y in &trims[j] {
                    separate(x, y, &mut pending, &mut budget)?;
                }
            }
            // Only the earlier path can be the exterior loop.
            if check_round_path(b, a[0].start(), 0., false, |p| p)? != (paths[j].0 == 0)
                || check_round_path(a, b[0].start(), 0., false, |p| p)?
            {
                return Err("curved opening outside the material".into());
            }
        }
    }
    Ok(())
}

fn check_polygon_rims(loops: &[Vec<Seg>], polygons: &[usize]) -> Result<(), String> {
    if polygons.is_empty() || polygons.len() == loops.len() {
        return Ok(());
    }
    for (i, path) in loops.iter().enumerate() {
        if path.len() < 2 || path.iter().all(|s| matches!(s, Seg::Line { .. })) {
            continue;
        }
        for &j in polygons {
            let polygon = &loops[j];
            let origin = polygon[0].start();
            let vertices: Vec<_> = polygon
                .iter()
                .map(|s| {
                    let [x, y] = s.start();
                    [x - origin[0], y - origin[1]]
                })
                .collect();
            let inside = check_path(
                path,
                origin,
                false,
                |p| p,
                |a, b| {
                    let mut gap = f64::INFINITY;
                    for (k, &c) in vertices.iter().enumerate() {
                        let d = vertices[(k + 1) % vertices.len()];
                        if distance(a, c, d) <= TOL || distance(b, c, d) <= TOL {
                            return Err("curve reaches a polygon edge".into());
                        }
                        gap = gap.min(chord_gap(a, b, c, d));
                    }
                    Ok(gap)
                },
            )?;
            if inside != (i == 0) || disk_in_polygon(path[0].start(), 0., polygon)? != (j == 0) {
                return Err("opening outside the material".into());
            }
        }
    }
    Ok(())
}

fn check_mixed_rims(loops: &[Vec<Seg>], holes: &[(P2, f64)]) -> Result<(), String> {
    let exterior = &loops[0];
    for (i, path) in loops.iter().enumerate() {
        if path.len() > 1 && path.iter().any(|s| !matches!(s, Seg::Line { .. })) {
            if let [Seg::Circle { c, r }] = exterior.as_slice() {
                check_round_path(path, *c, *r, true, |p| p)?;
            }
            for &(c, r) in holes {
                if check_round_path(path, c, r, false, |p| p)? != (i == 0) {
                    return Err("circular opening outside the material".into());
                }
            }
            continue;
        }
        if !path.iter().all(|s| matches!(s, Seg::Line { .. })) {
            continue;
        }
        if i != 0 {
            if let [Seg::Circle { c, r }] = exterior.as_slice() {
                // A disk is convex, so checking every vertex covers each full edge.
                for p in path.iter().map(Seg::start) {
                    let d = (c[0] - p[0]).hypot(c[1] - p[1]);
                    if !d.is_finite() || d + TOL >= *r {
                        return Err("polygonal opening leaves the circular rim".into());
                    }
                }
            }
        }
        for &(c, r) in holes {
            if disk_in_polygon(c, r, path)? != (i == 0) {
                return Err("circular opening outside the material".into());
            }
        }
    }
    Ok(())
}

struct Oval {
    centre: P2,
    unit: P2,
    a: f64,
    b: f64,
}

impl Oval {
    fn from_path(path: &[Seg]) -> Option<Self> {
        match path {
            [
                Seg::Ellipse {
                    c, major, minor, ..
                },
            ] => {
                let a = major[0].hypot(major[1]);
                Some(Self {
                    centre: *c,
                    unit: major.map(|x| x / a),
                    a,
                    b: *minor,
                })
            }
            [Seg::Circle { c, r }] => Some(Self {
                centre: *c,
                unit: [1., 0.],
                a: *r,
                b: *r,
            }),
            _ => None,
        }
    }

    // The inverse axis map sends the ellipse to a unit disk. A clearance
    // of TOL / b here guarantees at least TOL in sketch space.
    fn local(&self, p: P2) -> P2 {
        let [u, v] = self.unit;
        let (x, y) = (p[0] - self.centre[0], p[1] - self.centre[1]);
        [(x * u + y * v) / self.a, (y * u - x * v) / self.b]
    }

    // Bound a complete arc by its chord and the transformed unit-circle
    // sagitta. Subdivide only uncertain intervals. Never accept a pair on
    // the strength of the sampled points alone.
    fn clears(&self, other: &Self, inside: bool) -> bool {
        let d = (self.centre[0] - other.centre[0]).hypot(self.centre[1] - other.centre[1]);
        if inside && d + other.a + TOL < self.b {
            return true;
        }
        if !inside {
            if d > self.a + other.a + TOL {
                return true;
            }
            let [x, y] = other.local(self.centre);
            if x.hypot(y) <= 1. {
                return false;
            }
        }
        let margin = TOL / self.b;
        // Transform directions separately to avoid cancelling a large
        // common offset. The largest singular value of the 2x2 map bounds
        // both the transformed radius and the error of each chord.
        let [x, y] = self.local(other.centre);
        let [u, v] = self.unit;
        let [p, q] = other.unit;
        let (cos, sin) = (u * p + v * q, u * q - v * p);
        let (a, b) = (cos * other.a / self.a, -sin * other.b / self.a);
        let (c, d) = (sin * other.a / self.b, cos * other.b / self.b);
        let radius = 0.5 * ((a + d).hypot(b - c) + (a - d).hypot(b + c));
        if inside && x.hypot(y) + radius < 1. - margin {
            return true;
        }
        let sample = |t: f64| {
            let (s, cost) = t.sin_cos();
            [x + a * cost + b * s, y + c * cost + d * s]
        };
        let mut stack = Vec::new();
        let mut left = sample(0.);
        for i in 1..=4 {
            let end = i as f64 * std::f64::consts::FRAC_PI_2;
            let right = sample(end);
            stack.push((end - std::f64::consts::FRAC_PI_2, end, left, right));
            left = right;
        }
        let mut budget = 8192;
        while let Some((lo, hi, p, q)) = stack.pop() {
            if budget == 0 {
                return false;
            }
            budget -= 1;
            let error = 2. * ((hi - lo) * 0.25).sin().powi(2) * radius;
            let rp = p[0].hypot(p[1]);
            let rq = q[0].hypot(q[1]);
            if !rp.is_finite() || !rq.is_finite() {
                return false;
            }
            if inside {
                if rp.max(rq) >= 1. - margin {
                    return false;
                }
                if rp.max(rq) + error < 1. - margin {
                    continue;
                }
            } else {
                if rp.min(rq) <= 1. + margin {
                    return false;
                }
                if distance([0., 0.], p, q) > 1. + margin + error {
                    continue;
                }
            }
            if error <= margin * 0.25 {
                return false;
            }
            let mid = 0.5 * (lo + hi);
            let m = sample(mid);
            stack.push((mid, hi, m, q));
            stack.push((lo, mid, p, m));
        }
        true
    }
}

fn check_ellipses(loops: &[Vec<Seg>]) -> Result<(), String> {
    for (index, path) in loops.iter().enumerate() {
        if !matches!(path.as_slice(), [Seg::Ellipse { .. }]) {
            continue;
        }
        let oval = Oval::from_path(path).ok_or("missing ellipse")?;
        let margin = TOL / oval.b;
        for (i, polygon) in loops.iter().enumerate() {
            if i == index || (i < index && matches!(polygon.as_slice(), [Seg::Ellipse { .. }])) {
                continue;
            }
            if let Some(other) = Oval::from_path(polygon) {
                let clear = if i == 0 {
                    other.clears(&oval, true)
                } else {
                    oval.clears(&other, index == 0)
                };
                if !clear {
                    return Err("unresolved or overlapping conic rims".into());
                }
                continue;
            }
            if !polygon.iter().all(|s| matches!(s, Seg::Line { .. })) {
                // Contract only the major axis. The oval becomes a disk of
                // radius b and the original chord error still bounds the image.
                let [u, v] = oval.unit;
                let scale = oval.b / oval.a;
                let inside =
                    check_round_path(polygon, oval.centre, oval.b, index == 0, |[x, y]| {
                        [(u * x + v * y) * scale, u * y - v * x]
                    })?;
                if index != 0 && inside != (i == 0) {
                    return Err("elliptical opening outside the material".into());
                }
                continue;
            }
            if index == 0 {
                for p in polygon.iter().map(|s| oval.local(s.start())) {
                    if !(p[0].hypot(p[1]) + margin < 1.) {
                        return Err("polygonal opening leaves the ellipse".into());
                    }
                }
            } else if contains_disk([0.; 2], 1., polygon, |p| oval.local(p), margin)? != (i == 0) {
                return Err("elliptical opening outside the material".into());
            }
        }
    }
    Ok(())
}

// Use a complete circle for containment checks only. Keep the original
// arcs in the solid so each sketch edge still has its own wall.
fn split_circle(path: &[Seg]) -> Result<Option<Seg>, String> {
    let Some(&Seg::Arc { c, r, ccw, .. }) = path.first() else {
        return Ok(None);
    };
    if !path.iter().all(|s| {
        matches!(*s, Seg::Arc { c: p, r: q, .. }
        if (p[0] - c[0]).hypot(p[1] - c[1]) + (q - r).abs() <= TOL * 0.01)
    }) {
        return Ok(None);
    }
    let mut turn = 0.;
    for s in path {
        let Seg::Arc {
            c,
            a,
            b,
            ccw: forward,
            ..
        } = *s
        else {
            unreachable!()
        };
        if forward != ccw {
            return Err("circular boundary doubles back".into());
        }
        turn += super::sweep(c, a, b, forward);
    }
    if (turn - std::f64::consts::TAU).abs() * r > TOL || turn > 3. * std::f64::consts::PI {
        return Err("circular boundary must turn exactly once".into());
    }
    Ok(Some(Seg::Circle { c, r }))
}

// Chaining has already checked the endpoints. Opposite major vectors
// describe the same oval with the parameter shifted by half a turn.
fn split_ellipse(path: &[Seg]) -> Result<Option<Seg>, String> {
    let Seg::Ellipse {
        c,
        major,
        minor,
        sweep,
        ..
    } = path[0]
    else {
        return Ok(None);
    };
    let mut turn = 0.;
    let mut reversed = false;
    for s in path {
        let Seg::Ellipse {
            c: p,
            major: axis,
            minor: b,
            sweep: angle,
            ..
        } = *s
        else {
            return Ok(None);
        };
        if p != c || b != minor || (axis != major && axis != major.map(|x| -x)) {
            return Ok(None);
        }
        reversed |= angle.signum() != sweep.signum();
        turn += angle.abs();
    }
    let error = (turn - std::f64::consts::TAU).abs();
    if reversed || error * major[0].hypot(major[1]) > TOL || error > 1e-6 {
        return Err("elliptical boundary must turn exactly once".into());
    }
    Ok(Some(Seg::Ellipse {
        c,
        major,
        minor,
        start: 0.,
        sweep: std::f64::consts::TAU,
    }))
}

// A single extrusion has one exterior loop. A second island, a nested
// island or tangent holes cannot be represented as additional cap holes.
pub(super) fn check(loops: &[Vec<Seg>]) -> Result<(), String> {
    let mut rims = std::borrow::Cow::Borrowed(loops);
    for (i, path) in loops.iter().enumerate() {
        if path.len() < 2 {
            continue;
        }
        let rim = match path[0] {
            Seg::Arc { .. } => split_circle(path)?,
            Seg::Ellipse { .. } => split_ellipse(path)?,
            _ => None,
        };
        if let Some(rim) = rim {
            rims.to_mut()[i] = vec![rim];
        }
    }
    let loops = rims.as_ref();
    check_polygons(loops)?;
    check_curve_pairs(loops)?;
    check_ellipses(loops)?;
    let mut holes = Vec::new();
    for path in &loops[1..] {
        let [Seg::Circle { c, r }] = path.as_slice() else {
            continue;
        };
        if let [
            Seg::Circle {
                c: origin,
                r: outer,
            },
        ] = loops[0].as_slice()
        {
            if (c[0] - origin[0]).hypot(c[1] - origin[1]) + r + TOL >= *outer {
                return Err("circular opening leaves the outer rim".into());
            }
        }
        holes.push((*c, *r));
    }
    if !holes.is_empty() || matches!(loops[0][0], Seg::Circle { .. }) {
        check_mixed_rims(loops, &holes)?;
    }
    holes.sort_unstable_by(|(a, r), (b, s)| (a[0] - r).total_cmp(&(b[0] - s)));
    for (i, &(a, r)) in holes.iter().enumerate() {
        for &(b, s) in &holes[i + 1..] {
            if b[0] - s > a[0] + r + TOL {
                break;
            }
            if (a[0] - b[0]).hypot(a[1] - b[1]) <= r + s + TOL {
                return Err("circular openings overlap or touch".into());
            }
        }
    }
    Ok(())
}
