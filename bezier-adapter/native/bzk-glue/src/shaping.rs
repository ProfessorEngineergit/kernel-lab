//! Lofts and sweeps with options, and their union with the solid whose faces they start from.
use crate::general::sketch;
use crate::store::*;
use crate::In;
use bzk::gbrep::GBrep;
use bzk::gcreate::{self, LoftEnd, LoftOptions, LoftSection, Profile, Seg3, SweepOptions};
use bzk::geom::P3;
use std::rc::Rc;

fn curve(i: &mut In) -> R<Vec<Seg3>> {
    let mut all = Vec::new();
    for _ in 0..i.count()? {
        all.push(match i.count()? {
            0 => Seg3::Line { a: i.place()?, b: i.place()? },
            1 => Seg3::Arc { a: i.place()?, m: i.place()?, b: i.place()? },
            2 => Seg3::Circle { c: i.place()?, n: i.dir()?, r: i.num()? },
            3 => Seg3::Ellipse { c: i.place()?, a: i.place()?, b: i.place()?, from: i.num()?, turn: i.num()? },
            4 => Seg3::Spline { poles: (0..i.count()?).map(|_| i.place()).collect::<R<_>>()? },
            5 => {
                let id = i.num()?;
                let Item::Edge(g, e) = get(id)? else { return Err("expected an edge".into()) };
                all.extend(gcreate::edge_path(&g, e)?);
                continue;
            }
            _ => return Err("unknown path curve".into()),
        });
    }
    Ok(all)
}

/// How the walls leave an outline; `Along` only with one direction for the whole outline.
enum End {
    Known(LoftEnd<'static>),
    Along(P3, f64),
}

fn end(i: &mut In) -> R<End> {
    let (kind, k) = (i.count()?, i.num()?);
    Ok(End::Known(match kind {
        0 => LoftEnd::Free,
        1 => LoftEnd::Square(k),
        2 => LoftEnd::Angle(i.num()?.to_radians(), k),
        3 => return Ok(End::Along(i.dir()?, k)),
        4 => LoftEnd::Tangent(k),
        5 => LoftEnd::Plane(i.dir()?, k),
        6 => LoftEnd::Straight(k),
        _ => return Err("unknown end of a loft".into()),
    }))
}

enum Section {
    Sketch(Profile),
    Face(Rc<GBrep>, usize),
    Point(P3),
}

pub fn loft(i: &mut In) -> R<GBrep> {
    let (ruled, closed, keep_shape) = (i.num()? != 0.0, i.num()? != 0.0, i.num()? != 0.0);
    let (start, stop) = (end(i)?, end(i)?);
    let guides = (0..i.count()?).map(|_| curve(i)).collect::<R<Vec<_>>>()?;
    let centre = if i.num()? != 0.0 { Some(curve(i)?) } else { None };
    let mut own = Vec::new();
    for _ in 0..i.count()? {
        own.push(match i.count()? {
            0 => Section::Sketch(sketch(i)?.0),
            1 => {
                let (g, f) = face(i.num()?)?;
                Section::Face(g, f)
            }
            2 => Section::Point(i.place()?),
            _ => return Err("unknown section of a loft".into()),
        });
    }
    let sections: Vec<LoftSection> = own
        .iter()
        .map(|s| match s {
            Section::Sketch(p) => LoftSection::Profile(p),
            Section::Face(g, f) => LoftSection::Face(g, *f),
            Section::Point(p) => LoftSection::Point(*p),
        })
        .collect();
    let along = [&start, &stop].map(|e| if let End::Along(d, _) = e { *d } else { [0.0; 3] });
    let (first, last) = (|_: P3| along[0], |_: P3| along[1]);
    let made = |e, d| match e {
        End::Known(x) => x,
        End::Along(_, k) => LoftEnd::Along(d, k),
    };
    let o = LoftOptions { ruled, closed, keep_shape, guides, centre, start: made(start, &first as &dyn Fn(P3) -> P3), end: made(stop, &last) };
    gcreate::loft_with(&sections, &o)
}

pub fn sweep(i: &mut In) -> R<GBrep> {
    let (twist, scale) = (i.num()?.to_radians(), i.num()?);
    let (guided, guide_scales) = (i.num()? != 0.0, i.num()? != 0.0);
    let guide = if guided { Some(curve(i)?) } else { None };
    let path = curve(i)?;
    gcreate::sweep_with(&sketch(i)?.0, &path, &SweepOptions { twist, scale, guide, guide_scales })
}
