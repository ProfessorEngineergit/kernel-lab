//! Lines for sketches and drawings: outlines of flat faces, sections and views.

use crate::facts::{flat, of_face, push3};
use crate::store::R;
use bzk::gbrep::*;
use bzk::gdraw::{section, view, Lines};
use bzk::geom::*;

const SAG: f64 = 0.01;
const ANG: f64 = 0.1;

fn put(out: &mut Vec<f64>, lines: &Lines) {
    for l in lines.iter().filter(|l| l.len() > 1) {
        out.push(3.0 * l.len() as f64);
        l.iter().for_each(|&p| push3(out, p));
    }
}

/// Every flat face: a point and its normal, then its loops, the outer one first.
pub fn outlines(g: &GBrep, out: &mut Vec<f64>) -> R<()> {
    for f in 0..g.faces.len() {
        let Some(n) = flat(g, f) else { continue };
        let mut loops: Vec<Vec<P3>> = Vec::new();
        for w in &g.faces[f].wires {
            let mut l = Vec::new();
            for &(e, fw) in w {
                let ed = &g.edges[e];
                let Some(c) = &ed.curve else { continue };
                let k = if matches!(c, Curve::Line { .. }) { 1 } else { 24 };
                l.extend((0..k).map(|i| {
                    let s = i as f64 / k as f64;
                    c.at(if fw { ed.t0 + (ed.t1 - ed.t0) * s } else { ed.t1 + (ed.t0 - ed.t1) * s })
                }));
            }
            loops.push(l);
        }
        let area = |l: &Vec<P3>| (0..l.len()).map(|i| dot(n, cross(sub(l[i], l[0]), sub(l[(i + 1) % l.len()], l[0])))).sum::<f64>().abs();
        let Some(outer) = (0..loops.len()).max_by(|&a, &b| area(&loops[a]).total_cmp(&area(&loops[b]))) else { continue };
        loops.swap(0, outer);
        if loops[0].len() < 3 {
            continue;
        }
        push3(out, of_face(g, f)?.face_centre());
        push3(out, n);
        out.push(loops.len() as f64);
        for l in loops {
            out.push(l.len() as f64);
            l.into_iter().for_each(|p| push3(out, p));
        }
    }
    Ok(())
}

pub fn cut(g: &GBrep, o: P3, n: P3, out: &mut Vec<f64>) -> R<()> {
    put(out, &section(g, o, n, SAG, ANG)?);
    Ok(())
}

/// The level cut at a fraction of the height.
pub fn level(g: &GBrep, fraction: f64, out: &mut Vec<f64>) -> R<()> {
    if !(fraction > 0.0 && fraction < 1.0) {
        return Err("place the section strictly inside the body".into());
    }
    let b = bzk::gextent::bounds(g);
    cut(g, [0.0, 0.0, b.lo[2] + (b.hi[2] - b.lo[2]) * fraction], [0.0, 0.0, 1.0], out)
}

/// The body's corners, then how many lines are seen, those, and the hidden ones.
pub fn project(g: &GBrep, eye: P3, out: &mut Vec<f64>) -> R<()> {
    let [seen, hidden] = view(g, eye, SAG)?;
    out.push(g.verts.len() as f64);
    g.verts.iter().for_each(|v| push3(out, v.p));
    out.push(seen.iter().filter(|l| l.len() > 1).count() as f64);
    put(out, &seen);
    put(out, &hidden);
    Ok(())
}
