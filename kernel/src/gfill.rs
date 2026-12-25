//! Closes the gap that a face leaves by the faces around it going on, whatever their number and order.
//!
//! The faces beside the gap, each on its own surface without end, bound a cell next to it. Beside an edge
//! where the solid is convex the cell goes on behind the neighbour's surface, beside a concave one in
//! front of it. A smooth edge goes either way: behind, where the cell is added to the solid (a round comes
//! off an edge), in front, where it is taken away (a round comes out of a corner). The part of the cell
//! that lies at the gap and does not reach the box it is cut out of is put on or taken off.
use crate::gbool::{boolean_in_contact, BoolOp};
use crate::{gbrep::*, geom::*};

type R<T> = Result<T, String>;

const NOT: &str = "face edit: the faces around the gap close nothing";
/// Marks the faces of the box.
const WALL: u32 = u32::MAX;

/// A neighbour's surface: a point on it, the normal out of the solid there, whether the edge to the gap is
/// convex, concave or (None) smooth.
pub(crate) struct Side<'a> {
    pub(crate) surf: &'a Surface,
    pub(crate) p: P3,
    pub(crate) n: P3,
    pub(crate) convex: Option<bool>,
}

fn sides<'a>(g: &'a GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize]) -> R<Vec<Side<'a>>> {
    let mut out: Vec<(usize, Side)> = Vec::new();
    for &f in patch {
        for &(e, _) in g.faces[f].wires.iter().flatten() {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { continue };
            for &(h, _) in ef[e].iter().filter(|u| !patch.contains(&u.0)) {
                let p = c.at(0.5 * (ed.t0 + ed.t1));
                let n = crate::gfillet_chain::out_n(g, h, p).ok_or("face edit: no normal beside the gap")?;
                let convex = if crate::gfillet::smooth_edge(g, e) { None } else { Some(crate::gfillet::inner_edge(g, e).ok_or(NOT)? == false) };
                match out.iter().find(|x| x.0 == h) {
                    Some(x) if x.1.convex != convex => return Err("face edit: a face that goes round the gap both ways".into()),
                    Some(_) => {}
                    None => out.push((h, Side { surf: &g.faces[h].surf, p, n, convex })),
                }
            }
        }
    }
    Ok(out.into_iter().map(|x| x.1).collect())
}

/// Cuts the cell down to one side of a surface: behind it, where the solid is, or in front.
pub(crate) fn cut_to(cell: &GBrep, s: &Side, behind: bool, c: P3, reach: f64) -> R<GBrep> {
    let away = |ax: &Ax| {
        let d = sub(s.p, ax.o);
        let out = sub(d, mul(ax.z, dot(d, ax.z)));
        dot(s.n, out) > 0.0
    };
    // The solid lies within a round face, or a round face goes round a hollow of it.
    let (tool, within) = match s.surf {
        Surface::Plane(ax) => {
            let o = add(c, mul(s.n, dot(sub(s.p, c), s.n)));
            let (x, z) = (ax.x, mul(s.n, -1.0));
            let y = cross(z, x);
            let l = 4.0 * reach;
            (crate::gprim::box_brep(madd(madd(o, x, -0.5 * l), y, -0.5 * l), x, y, z, [l, l, l]), true)
        }
        Surface::Cyl(ax, r) => {
            let h = dot(sub(c, ax.o), ax.z);
            (crate::gprim::cylinder_brep(madd(ax.o, ax.z, h - 2.0 * reach), ax.z, ax.x, *r, 4.0 * reach), away(ax))
        }
        Surface::Cone(ax, r, a) => {
            let h = dot(sub(c, ax.o), ax.z);
            let (mut lo, mut hi) = (h - 2.0 * reach, h + 2.0 * reach);
            let at = |h: f64| r + h * a.tan();
            if !(at(dot(sub(s.p, ax.o), ax.z)) > 0.0) {
                return Err("face edit: a cone beyond its tip".into());
            }
            let tip = -r / a.tan();
            let (mut rl, mut rh) = (at(lo), at(hi));
            if rl <= 0.0 {
                (lo, rl) = (tip, 0.0);
            }
            if rh <= 0.0 {
                (hi, rh) = (tip, 0.0);
            }
            let mut pts = vec![[0.0, lo], [rl, lo], [rh, hi], [0.0, hi]];
            pts.dedup();
            let n = pts.len();
            let sides = (0..n).map(|k| crate::gcreate::Seg2::Line { a: pts[k], b: pts[(k + 1) % n] }).collect();
            let y = ax.z;
            let p = crate::gcreate::Profile { o: ax.o, n: cross(ax.x, y), x: ax.x, loops: vec![sides] };
            (crate::gcreate::revolve(&p, ax.o, ax.z, std::f64::consts::TAU, 0.0)?, away(ax))
        }
        Surface::Sphere(ax, r) => (crate::gprim::sphere_brep(ax.o, ax.z, ax.x, *r), dot(s.n, sub(s.p, ax.o)) > 0.0),
        _ => return Err("face edit: a gap beside a face of this kind".into()),
    };
    boolean_in_contact(cell, &tool, if within == behind { BoolOp::Common } else { BoolOp::Cut })
}

/// Its solids, each alone.
pub(crate) fn pieces(g: &GBrep) -> Vec<GBrep> {
    (0..g.solids.len()).map(|s| alone(g, s)).collect()
}

/// One solid of several.
fn alone(g: &GBrep, s: usize) -> GBrep {
    let mut h = g.clone();
    let shells = std::mem::take(&mut h.shells);
    h.solids.clear();
    h.faces.clear();
    let mut of = vec![usize::MAX; g.faces.len()];
    let mut mine = Vec::new();
    for &k in &g.solids[s] {
        let sh = shells[k].iter().map(|&f| { of[f] = h.faces.len(); h.faces.push(g.faces[f].clone()); of[f] }).collect();
        h.shells.push(sh);
        mine.push(h.shells.len() - 1);
    }
    h.solids.push(mine);
    for ed in &mut h.edges {
        ed.pcs.retain_mut(|x| { x.0 = of[x.0]; x.0 != usize::MAX });
    }
    crate::gfillet::compact(&mut h);
    h
}

/// The solid with the gap closed by putting on (`grow`) or taking off.
fn closed(g: &GBrep, patch: &[usize], around: &[Side], grow: bool, before: f64) -> R<GBrep> {
    let mut marked = g.clone();
    marked.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let patched = |f: &GFace| patch.iter().any(|&k| f.tag == k as u32 + 1);
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for b in patch.iter().map(|&f| crate::gxsect::box_of_face(g, f)) {
        for k in 0..3 {
            (lo[k], hi[k]) = (lo[k].min(b.0[k]), hi[k].max(b.1[k]));
        }
    }
    if !(dist(lo, hi) < f64::INFINITY) {
        return Err(NOT.into());
    }
    let c = mul(add(lo, hi), 0.5);
    let mut why = NOT.to_string();
    for wide in [1.7, 7.3] {
        let reach = wide * dist(lo, hi);
        // Turned, so that no face of it lies on one of the solid's.
        let z = unit([0.267, 0.534, 0.802]);
        let x = unit(cross(z, [0.31, -0.2, 0.93]));
        let y = cross(z, x);
        let corner = [x, y, z].iter().fold(c, |p, d| madd(p, *d, -reach));
        let mut cell = crate::gprim::box_brep(corner, x, y, z, [2.0 * reach; 3]);
        cell.faces.iter_mut().for_each(|f| f.tag = WALL);
        for s in around {
            cell = cut_to(&cell, s, s.convex.unwrap_or(grow), c, reach)?;
        }
        let parts = boolean_in_contact(&cell, &marked, if grow { BoolOp::Cut } else { BoolOp::Common })?;
        let at_gap: Vec<GBrep> = (0..parts.solids.len()).map(|s| alone(&parts, s)).filter(|p| p.faces.iter().any(patched)).collect();
        if at_gap.is_empty() {
            return Err(NOT.into());
        }
        if at_gap.iter().any(|p| p.faces.iter().any(|f| f.tag == WALL)) {
            why = "face edit: the faces around the gap do not close it".into();
            continue;
        }
        let mut r = marked.clone();
        for mut p in at_gap {
            p.faces.iter_mut().for_each(|f| f.tag = 0);
            r = boolean_in_contact(&r, &p, if grow { BoolOp::Fuse } else { BoolOp::Cut })?;
        }
        if r.faces.iter().any(patched) || r.solids.len() != g.solids.len() {
            return Err(NOT.into());
        }
        // The neighbours and what they went on by are one face each.
        let (mut r, _) = crate::gunify::unify_where(&r, &|a, b| r.faces[a].tag == 0 || r.faces[b].tag == 0);
        r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
        let dv = crate::gmass::volume(&r).ok_or(NOT)? - before;
        if !(dv.abs() > 1e-12 * before) || (dv > 0.0) != grow {
            return Err(NOT.into());
        }
        return Ok(r);
    }
    Err(why)
}

/// The solid without these faces, which hang together.
pub(crate) fn remove(g: &GBrep, faces: &[usize]) -> R<GBrep> {
    let ef = crate::gshell::edge_faces(g);
    let around = sides(g, &ef, faces)?;
    if around.is_empty() || around.len() > 24 {
        return Err(NOT.into());
    }
    let before = crate::gmass::volume(g).ok_or(NOT)?;
    let (up, down) = (around.iter().filter(|s| s.convex == Some(true)).count(), around.iter().filter(|s| s.convex == Some(false)).count());
    let ways: &[bool] = match (up, down) {
        (0, 0) => &[true, false],
        (_, 0) => &[true],
        (0, _) => &[false],
        _ => &[true, false],
    };
    let mut found: Vec<GBrep> = Vec::new();
    let mut why = NOT.to_string();
    for &grow in ways {
        match closed(g, faces, &around, grow, before) {
            Ok(x) => found.push(x),
            Err(e) => {
                if std::env::var_os("BZK_DEBUG_EDIT").is_some() {
                    eprintln!("cell, {}: {e}", if grow { "put on" } else { "taken off" });
                }
                why = e;
            }
        }
    }
    // Where the gap closes both ways nothing says which one is meant.
    if found.len() > 1 {
        return Err("face edit: the faces around the gap close it in two ways".into());
    }
    found.pop().ok_or(why)
}
