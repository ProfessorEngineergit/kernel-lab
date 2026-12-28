//! From a grid of pieces to a B-rep: stations along the motion, each with the outline's pieces as
//! edges; rails, the ways of the corners from one station to the next; walls between them.

use super::seg::{Piece, R, TOL};
use crate::gbrep::*;
use crate::geom::*;

/// The way of a corner between two stations.
#[derive(Clone, Debug)]
pub(crate) enum Rail {
    Way(Piece),
    /// The corner stays where it is (a point on the axis); the range is that of its line on the
    /// walls that collapse there.
    Still(f64, f64),
}

#[derive(Clone, Debug)]
pub(crate) struct Wall {
    /// A plane's normal points out of the solid.
    pub surf: Surface,
    /// Parameter curves along the station before, the rail at the piece's end, the station behind
    /// and the rail at the piece's start, each in its edge's own direction. None on a plane.
    pub pcs: Option<[PCurve; 4]>,
}

/// One loop on its way through the stations.
#[derive(Clone, Debug, Default)]
pub(crate) struct Strip {
    /// Per station, the loop's pieces.
    pub sec: Vec<Vec<Piece>>,
    /// Per step, the rail of each piece's start.
    pub rail: Vec<Vec<Rail>>,
    /// Per step and piece; None for a piece on the axis, which sweeps nothing.
    pub wall: Vec<Vec<Option<Wall>>>,
    /// The first (last) station is a point: its pieces only say where it is and over which
    /// parameters the walls collapse there.
    pub tip: [bool; 2],
}

pub(crate) fn iso_v(u0: f64, du: f64, v: f64) -> PCurve { PCurve::Line { o: [u0, v], d: [du, 0.0] } }
pub(crate) fn iso_u(u: f64, v0: f64, dv: f64) -> PCurve { PCurve::Line { o: [u, v0], d: [0.0, dv] } }

/// The plane through p with unit normal n, facing out.
pub(crate) fn plane(p: P3, n: P3, x: P3) -> Wall { Wall { surf: Surface::Plane(Ax::new(p, n, Some(x))), pcs: None } }

type Use = (usize, bool, Option<PCurve>);

struct Made {
    g: GBrep,
}

impl Made {
    fn vert(&mut self, p: P3) -> usize {
        self.g.verts.push(GVert { p, tol: TOL });
        self.g.verts.len() - 1
    }
    fn edge(&mut self, p: &Piece, v0: usize, v1: usize) -> usize {
        self.g.edges.push(GEdge { curve: Some(p.c.clone()), t0: p.t0, t1: p.t1, v0, v1, tol: TOL, pcs: Vec::new().into() });
        self.g.edges.len() - 1
    }
    /// A face from wires that run counter-clockwise seen from outside.
    fn face(&mut self, surf: Surface, wires: Vec<Vec<Use>>) -> R<usize> {
        let fi = self.g.faces.len();
        let mut rev = false;
        if !matches!(surf, Surface::Plane(_)) {
            // The sign of the area in the parameters tells which way the surface faces.
            let mut area = 0.0;
            for w in &wires {
                let mut pts: Vec<P2> = Vec::new();
                for (e, fw, pc) in w {
                    let (Some(pc), ed) = (pc, &self.g.edges[*e]) else { return Err("a wall without parameter curves".into()) };
                    for k in 0..8 {
                        let f = k as f64 / 8.0;
                        pts.push(pc.at(ed.t0 + (ed.t1 - ed.t0) * if *fw { f } else { 1.0 - f }));
                    }
                }
                let o = pts[0];
                for i in 0..pts.len() {
                    let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                    area += 0.5 * ((a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]));
                }
            }
            if !(area.abs() > 0.0) {
                return Err("a wall without area".into());
            }
            rev = area < 0.0;
        }
        let mut out = Vec::new();
        for mut w in wires {
            if rev {
                w.reverse();
                w.iter_mut().for_each(|u| u.1 = !u.1);
            }
            for (e, fw, pc) in &w {
                let Some(pc) = pc else { continue };
                let twice = w.iter().filter(|u| u.0 == *e).count() == 2;
                let pcs = &mut self.g.edges[*e].pcs;
                if !twice {
                    pcs.push((fi, pc.clone(), None));
                } else if *fw {
                    // A seam: the curve of the forward use first.
                    let other = w.iter().find(|u| u.0 == *e && !u.1).and_then(|u| u.2.clone());
                    pcs.push((fi, pc.clone(), other));
                }
            }
            out.push(w.into_iter().map(|u| (u.0, u.1)).collect());
        }
        self.g.faces.push(GFace { surf, rev, wires: out.into(), tol: TOL, tag: 0 });
        Ok(fi)
    }
}

/// The solids of a grid: per region its strips (outer loop first). An open motion is closed by two
/// caps, given by their frames (normals facing out); without caps the last step leads back to the
/// first station.
pub(crate) fn assemble(shapes: &[Vec<Strip>], caps: Option<[Ax; 2]>) -> R<GBrep> { closed_by(shapes, caps.map(|c| c.map(Some))) }

/// The same, where an open motion's end may be a point, which needs no cap.
pub(crate) fn closed_by(shapes: &[Vec<Strip>], caps: Option<[Option<Ax>; 2]>) -> R<GBrep> {
    let mut m = Made { g: GBrep::default() };
    let mut shells: Vec<Vec<Vec<usize>>> = Vec::new();
    for strips in shapes {
        let mut own: Vec<Vec<usize>> = Vec::new();
        let mut ends: [Vec<Vec<Use>>; 2] = [Vec::new(), Vec::new()];
        for s in strips {
            let steps = s.rail.len();
            let ns = s.sec.len();
            let n = s.sec[0].len();
            let next = |k: usize| if caps.is_some() { k + 1 } else { (k + 1) % steps };
            // Corners; one that does not move is the same vertex at both stations.
            let mut vid = vec![vec![usize::MAX; n]; ns];
            for i in 0..n {
                for k in 0..ns {
                    if k > 0 && matches!(s.rail[k - 1][i], Rail::Still(..)) {
                        vid[k][i] = vid[k - 1][i];
                    }
                    let tip = (k == 0 && s.tip[0]) || (k + 1 == ns && s.tip[1]);
                    if tip && i > 0 {
                        vid[k][i] = vid[k][0];
                    }
                    if vid[k][i] == usize::MAX {
                        vid[k][i] = m.vert(s.sec[k][i].a());
                    }
                }
            }
            let mut sec = vec![vec![usize::MAX; n]; ns];
            let mut rail = vec![vec![usize::MAX; n]; steps];
            let mut faces = Vec::new();
            // A piece no wall uses lies on the axis: one edge for all stations it stays at.
            let on_axis = |j: usize| (0..steps).all(|k| s.wall[k][j].is_none());
            let point = |k: usize| (k == 0 && s.tip[0]) || (k + 1 == ns && s.tip[1]);
            macro_rules! sec_edge {
                ($k:expr, $j:expr) => {{
                    let k = if on_axis($j) && vid[$k][$j] == vid[0][$j] { 0 } else { $k };
                    if point(k) {
                        // Each wall has a collapsed edge of its own.
                        let p = &s.sec[k][$j];
                        m.g.edges.push(GEdge { curve: None, t0: p.t0, t1: p.t1, v0: vid[k][0], v1: vid[k][0], tol: TOL, pcs: Vec::new().into() });
                        sec[k][$j] = m.g.edges.len() - 1;
                    } else if sec[k][$j] == usize::MAX {
                        sec[k][$j] = m.edge(&s.sec[k][$j], vid[k][$j], vid[k][($j + 1) % n]);
                    }
                    sec[k][$j]
                }};
            }
            macro_rules! rail_edge {
                ($k:expr, $i:expr) => {{
                    let (k, i): (usize, usize) = ($k, $i);
                    // Where a corner stays, each wall has a collapsed edge of its own.
                    if rail[k][i] == usize::MAX || matches!(s.rail[k][i], Rail::Still(..)) {
                        let (a, b) = (vid[k][i], vid[next(k)][i]);
                        rail[k][i] = match &s.rail[k][i] {
                            Rail::Way(p) => m.edge(p, a, b),
                            Rail::Still(t0, t1) => {
                                m.g.edges.push(GEdge { curve: None, t0: *t0, t1: *t1, v0: a, v1: a, tol: TOL, pcs: Vec::new().into() });
                                m.g.edges.len() - 1
                            }
                        };
                    }
                    rail[k][i]
                }};
            }
            for k in 0..steps {
                for j in 0..n {
                    let Some(w) = &s.wall[k][j] else { continue };
                    let i1 = (j + 1) % n;
                    let flat = w.pcs.is_none();
                    let still = |i: usize| matches!(s.rail[k][i], Rail::Still(..));
                    let pc = |q: usize| w.pcs.as_ref().map(|p| p[q].clone());
                    let mut wire: Vec<Use> = Vec::new();
                    let ring = flat && next(k) == k;
                    if !ring && !(flat && point(k)) {
                        wire.push((sec_edge!(k, j), true, pc(0)));
                    }
                    if !(flat && still(i1)) {
                        wire.push((rail_edge!(k, i1), true, pc(1)));
                    }
                    if !ring && !(flat && point(next(k))) {
                        wire.push((sec_edge!(next(k), j), false, pc(2)));
                    }
                    if !(flat && still(j)) {
                        wire.push((rail_edge!(k, j), false, pc(3)));
                    }
                    // A flat ring has its two rims, and no seam.
                    let wires = if ring { wire.into_iter().map(|u| vec![u]).collect() } else { vec![wire] };
                    let wires = if ring { outer_first(&m.g, wires) } else { wires };
                    faces.push(m.face(w.surf.clone(), wires)?);
                }
            }
            if let Some(c) = &caps {
                if c[0].is_some() {
                    ends[0].push((0..n).rev().map(|j| (sec_edge!(0, j), false, None)).collect());
                }
                if c[1].is_some() {
                    ends[1].push((0..n).map(|j| (sec_edge!(ns - 1, j), true, None)).collect());
                }
            }
            own.push(faces);
        }
        if let Some(c) = &caps {
            let mut all: Vec<usize> = own.concat();
            for (ax, wires) in c.iter().zip(ends) {
                let Some(ax) = ax else { continue };
                all.push(m.face(Surface::Plane(*ax), wires)?);
            }
            own = vec![all];
        }
        shells.push(own);
    }
    let mut g = m.g;
    for own in shells {
        let first = g.shells.len();
        g.shells.extend(own);
        g.solids.push((first..g.shells.len()).collect());
    }
    Ok(g)
}

/// The rims of a flat ring, the longer one first.
fn outer_first(g: &GBrep, mut w: Vec<Vec<Use>>) -> Vec<Vec<Use>> {
    let size = |w: &Vec<Use>| -> f64 {
        let e = &g.edges[w[0].0];
        e.curve.as_ref().map_or(0.0, |c| (0..16).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 16.0), c.at(e.t0 + (e.t1 - e.t0) * (k + 1) as f64 / 16.0))).sum())
    };
    w.sort_by(|a, b| size(b).total_cmp(&size(a)));
    w
}
