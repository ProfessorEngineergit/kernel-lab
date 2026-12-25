//! Runs with sizes given at places along them, and with sections of another shape (shape.rs).
//!
//! The run is divided at the places, so that every segment has one piece of the law. A segment whose size
//! stays keeps its exact surface; the others are built point by point (free.rs).

use super::*;
use crate::gmass::arc_length;

/// A place on a run: which segment, the curve's parameter, the length from the run's start.
struct Spot {
    k: usize,
    t: f64,
    s: f64,
}

/// Blends the runs through the picked edges, all convex. `at`: sizes at places along the run, or one without
/// a place that matters.
#[allow(clippy::too_many_arguments)]
pub(crate) fn blend_with(g: &GBrep, picks: &[usize], at: &[(P3, f64)], smooth: bool, fillet: bool, style: Style, scale: f64, tol: f64) -> R<GBrep> {
    let size = at.iter().map(|x| x.1).fold(0.0, f64::max);
    let mut c = Ctx { g: g.clone(), fillet, size, scale, tol, made: Vec::new(), touched: Vec::new(), fresh: Vec::new(), corners: Vec::new(), legs: None, opened: Vec::new() };
    let one = at.iter().all(|x| x.1 == size);
    let mut picks = picks.to_vec();
    if one {
        c.open_circles(&mut picks)?;
    }
    c.open_closed(&mut picks)?;
    if !one {
        c.divide(picks[0], &picks, at)?;
    }
    let mut runs: Vec<(usize, usize, bool)> = Vec::new();
    let (mut seen, mut ends): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
    for &e in &picks {
        if seen.contains(&e) {
            continue;
        }
        let (r, closed) = c.track(e, &picks)?;
        seen.extend(r.iter().map(|s| s.e));
        ends.extend(r.iter().flat_map(|s| s.v));
        runs.push((e, r.len(), closed));
    }
    // Every vertex between two edges of one run is there twice.
    ends.sort_unstable();
    if ends.chunk_by(|a, b| a == b).any(|v| v.len() > 2) || {
        let open: usize = runs.iter().filter(|r| !r.2).count();
        ends.chunk_by(|a, b| a == b).filter(|v| v.len() == 1).count() != 2 * open
    } {
        return Err("blend: rounds of this kind that meet in a corner".into());
    }
    for (e, n, closed) in runs {
        let (mut run, now) = c.track(e, &picks)?;
        if run.len() != n || now != closed {
            return Err("blend: two blends meet".into());
        }
        if !one {
            c.give_law(&mut run, closed, at, smooth)?;
        }
        for s in &mut run {
            s.style = style;
            if style != Style::Ball && s.sweep.take().is_some() {
                s.bent = true;
            }
        }
        c.blend_run(&run, closed)?;
    }
    c.check()?;
    crate::gfillet::compact(&mut c.g);
    c.g.fix_tolerances();
    Ok(c.g)
}

impl Ctx {
    /// Divides picked closed edges that are still whole; the picks then name the pieces.
    fn open_closed(&mut self, picks: &mut Vec<usize>) -> R<()> {
        for k in 0..picks.len() {
            let e = picks[k];
            let ed = self.g.edges[e].clone();
            let (true, Some(c)) = (ed.v0 == ed.v1, &ed.curve) else { continue };
            for j in [2.0, 1.0] {
                let t = ed.t0 + (ed.t1 - ed.t0) * j / 3.0;
                let v = self.vert(c.at(t), ed.tol);
                picks.push(self.split_at(e, t, v));
            }
        }
        Ok(())
    }

    /// Where a point lies on a run. Next to a vertex it is the vertex.
    fn spot(&self, run: &[Seg], p: P3) -> R<Spot> {
        let mut best: Option<(f64, usize, f64)> = None;
        for (k, s) in run.iter().enumerate() {
            let ed = &self.g.edges[s.e];
            let c = ed.curve.as_ref().ok_or("blend: an edge without a curve")?;
            let at = |x: f64| ed.t0 + (ed.t1 - ed.t0) * x;
            let near = (0..=128).map(|j| at(j as f64 / 128.0)).min_by(|a, b| dist(c.at(*a), p).total_cmp(&dist(c.at(*b), p))).unwrap();
            let mut t = c.project(p, Some(near));
            if let Some(w) = c.period() {
                t += w * ((near - t) / w).round();
            }
            let t = [t.clamp(ed.t0, ed.t1), near].into_iter().min_by(|a, b| dist(c.at(*a), p).total_cmp(&dist(c.at(*b), p))).unwrap();
            let d = dist(c.at(t), p);
            if best.is_none_or(|b| d < b.0) {
                best = Some((d, k, t));
            }
        }
        let (d, k, t) = best.ok_or("blend: no run")?;
        if d > 1e-3 * self.scale {
            return Err("blend: a place for a radius does not lie on the run".into());
        }
        let ed = &self.g.edges[run[k].e];
        let c = ed.curve.as_ref().unwrap();
        let (a, b) = (arc_length(c, ed.t0, t), arc_length(c, t, ed.t1));
        let slack = 100.0 * self.tol;
        let t = if a < slack { ed.t0 } else if b < slack { ed.t1 } else { t };
        let own = if t == ed.t0 { 0.0 } else if t == ed.t1 { a + b } else { a };
        let own = if run[k].fwd { own } else { a + b - own };
        let before: f64 = run[..k].iter().map(|s| self.length(s)).sum();
        Ok(Spot { k, t, s: before + own })
    }

    fn length(&self, s: &Seg) -> f64 {
        let ed = &self.g.edges[s.e];
        arc_length(ed.curve.as_ref().unwrap(), ed.t0, ed.t1)
    }

    /// Divides the run's edges at the places inside them.
    fn divide(&mut self, e: usize, picks: &[usize], at: &[(P3, f64)]) -> R<()> {
        let (run, _) = self.track(e, picks)?;
        if picks.iter().any(|p| run.iter().all(|s| s.e != *p)) {
            return Err("blend: sizes at places along several runs at once".into());
        }
        let mut cuts: Vec<(usize, f64)> = Vec::new();
        for (p, _) in at {
            let x = self.spot(&run, *p)?;
            let e = run[x.k].e;
            let ed = &self.g.edges[e];
            if x.t > ed.t0 && x.t < ed.t1 {
                cuts.push((e, x.t));
            }
        }
        // The later ones on an edge first: it keeps its start.
        cuts.sort_by(|a, b| b.1.total_cmp(&a.1));
        for (k, &(e, t)) in cuts.iter().enumerate() {
            let c = self.g.edges[e].curve.clone().unwrap();
            if cuts[..k].iter().any(|x| x.0 == e && dist(c.at(x.1), c.at(t)) < 100.0 * self.tol) {
                continue;
            }
            let v = self.vert(c.at(t), self.g.edges[e].tol);
            self.split_at(e, t, v);
        }
        Ok(())
    }

    /// The sizes at the places, as a law for each segment.
    fn give_law(&self, run: &mut [Seg], closed: bool, at: &[(P3, f64)], smooth: bool) -> R<()> {
        if run.iter().any(|s| s.mitre != [false; 2]) {
            return Err("blend: a changing radius over a turn of the edges".into());
        }
        let lens: Vec<f64> = run.iter().map(|s| self.length(s)).collect();
        let all: f64 = lens.iter().sum();
        let slack = 100.0 * self.tol;
        let mut spots = Vec::new();
        for (p, r) in at {
            let s = self.spot(run, *p)?.s;
            spots.push((if closed && all - s < slack { 0.0 } else { s }, *r));
        }
        spots.sort_by(|a, b| a.0.total_cmp(&b.0));
        if spots.windows(2).any(|w| w[1].0 - w[0].0 < slack && w[0].1 != w[1].1) {
            return Err("blend: two radii at one place".into());
        }
        spots.dedup_by(|a, b| a.0 - b.0 < slack);
        let laws = shape::law(&spots, smooth, closed.then_some(all));
        let mut l = 0.0;
        let least = spots.iter().map(|s| s.1).min_by(f64::total_cmp);
        for (s, len) in run.iter_mut().zip(lens) {
            s.least = least;
            let (from, c) = laws[laws.partition_point(|p| p.0 < l + 0.5 * len) - 1];
            let law = shape::Law { c, from: if from.is_finite() { l - from } else { 0.0 } };
            l += len;
            let (a, b) = (law.at(0.0), law.at(len));
            if law.constant() {
                s.resize(a);
                // The exact special form was made for the largest size.
                if s.sweep.take().is_some() {
                    s.bent = true;
                }
                continue;
            }
            s.resize(a.max(b));
            s.law = Some(law);
            s.sweep = None;
            s.bent = true;
            let ed = &self.g.edges[s.e];
            let (p, d) = ed.curve.as_ref().unwrap().d1(if s.fwd { ed.t0 } else { ed.t1 });
            let ax = Ax::new(p, mul(unit(d), if s.fwd { 1.0 } else { -1.0 }), None);
            s.path = Path::Line { p, d: ax.z, x: ax.x, y: ax.y };
        }
        Ok(())
    }
}

impl Seg {
    fn resize(&mut self, r: f64) {
        let k = r / self.size;
        self.size = r;
        self.t *= k;
        self.legs = self.legs.map(|l| l * k);
        self.c = self.c.map(|x| x * k);
    }
}
