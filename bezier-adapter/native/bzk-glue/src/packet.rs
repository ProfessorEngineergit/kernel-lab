//! A body as bytes, to hand some of its solids to another worker.

use crate::store::R;
use bzk::gbrep::*;
use bzk::geom::*;
use bzk::stepin::Part;

/// Bytes on their way out, or only how many there will be: a body of an assembly takes hundreds of
/// megabytes, and a buffer that grows twice that.
#[derive(Default)]
struct Out(Vec<u8>, Option<usize>);

impl Out {
    fn b(&mut self, b: &[u8]) {
        match &mut self.1 {
            Some(n) => *n += b.len(),
            None => self.0.extend_from_slice(b),
        }
    }
    fn n(&mut self, n: usize) { self.b(&(n as u32).to_le_bytes()); }
    fn f(&mut self, v: &[f64]) { v.iter().for_each(|x| self.b(&x.to_le_bytes())); }
    fn fs(&mut self, v: &[f64]) {
        self.n(v.len());
        self.f(v);
    }
    fn ax(&mut self, a: &Ax) { [a.o, a.z, a.x, a.y].iter().for_each(|p| self.f(p)); }
    fn poles(&mut self, p: &[[f64; 4]]) {
        self.n(p.len());
        p.iter().for_each(|p| self.f(p));
    }
    fn knots(&mut self, k: &Knots) {
        self.n(k.deg);
        self.fs(&k.k);
    }
    fn curve(&mut self, c: &Curve) {
        match c {
            Curve::Line { p, d } => { self.n(1); self.f(p); self.f(d) }
            Curve::Circle { ax, r } => { self.n(2); self.ax(ax); self.f(&[*r]) }
            Curve::Ellipse { ax, a, b } => { self.n(3); self.ax(ax); self.f(&[*a, *b]) }
            Curve::Nurbs(n) => { self.n(4); self.knots(&n.kn); self.poles(&n.pw); self.n(usize::from(n.rational)); self.n(usize::from(n.periodic)) }
        }
    }
    fn surface(&mut self, s: &Surface) {
        match s {
            Surface::Plane(a) => { self.n(0); self.ax(a) }
            Surface::Cyl(a, r) => { self.n(1); self.ax(a); self.f(&[*r]) }
            Surface::Cone(a, r, t) => { self.n(2); self.ax(a); self.f(&[*r, *t]) }
            Surface::Sphere(a, r) => { self.n(3); self.ax(a); self.f(&[*r]) }
            Surface::Torus(a, m, r) => { self.n(4); self.ax(a); self.f(&[*m, *r]) }
            Surface::Nurbs(n) => { self.n(5); self.knots(&n.ku); self.knots(&n.kv); self.poles(&n.pw); [n.rational, n.uclosed, n.vclosed].into_iter().for_each(|b| self.n(usize::from(b))) }
            Surface::Extrusion(c, d) => { self.n(6); self.curve(c); self.f(d) }
            Surface::Revolution(c, o, a) => { self.n(7); self.curve(c); self.f(o); self.f(a) }
        }
    }
    fn pcurve(&mut self, p: &PCurve) {
        match p {
            PCurve::Line { o, d } => { self.n(1); self.f(o); self.f(d) }
            PCurve::Spline { knots, poles } => { self.n(2); self.fs(knots); self.n(poles.len()); poles.iter().for_each(|p| self.f(p)) }
            PCurve::Trig { o, d, x, y } => { self.n(3); [o, d, x, y].into_iter().for_each(|p| self.f(p)) }
        }
    }
}

pub fn write(g: &GBrep) -> Vec<u8> {
    let mut size = Out(Vec::new(), Some(0));
    write_to(&mut size, g);
    let mut o = Out(Vec::with_capacity(size.1.unwrap()), None);
    write_to(&mut o, g);
    o.0
}

fn write_to(o: &mut Out, g: &GBrep) {
    o.n(g.verts.len());
    g.verts.iter().for_each(|v| { o.f(&v.p); o.f(&[v.tol]) });
    o.n(g.edges.len());
    for e in &g.edges {
        o.f(&[e.t0, e.t1, e.tol]);
        o.n(e.v0);
        o.n(e.v1);
        if let Some(c) = &e.curve { o.curve(c) } else { o.n(0) }
        o.n(e.pcs.len());
        for (f, a, b) in &e.pcs {
            o.n(*f);
            o.pcurve(a);
            if let Some(b) = b { o.pcurve(b) } else { o.n(0) }
        }
    }
    o.n(g.faces.len());
    for f in &g.faces {
        o.surface(&f.surf);
        o.n(usize::from(f.rev));
        o.f(&[f.tol]);
        o.n(f.wires.len());
        for w in &f.wires {
            o.n(w.len());
            w.iter().for_each(|&(e, fw)| { o.n(e); o.n(usize::from(fw)) });
        }
    }
    for lists in [&g.shells, &g.solids] {
        o.n(lists.len());
        for l in lists {
            o.n(l.len());
            l.iter().for_each(|&x| o.n(x));
        }
    }
}

struct Src<'a>(&'a [u8]);

impl Src<'_> {
    fn take<const N: usize>(&mut self) -> R<[u8; N]> {
        let (a, b) = self.0.split_at_checked(N).ok_or("a cut-off packet")?;
        self.0 = b;
        Ok(a.try_into().unwrap())
    }
    fn n(&mut self) -> R<usize> { Ok(u32::from_le_bytes(self.take()?) as usize) }
    /// A length, no longer than what is left.
    fn many(&mut self) -> R<usize> {
        let n = self.n()?;
        if n > self.0.len() { Err("a broken packet".into()) } else { Ok(n) }
    }
    fn b(&mut self) -> R<bool> { Ok(self.n()? != 0) }
    fn x(&mut self) -> R<f64> { Ok(f64::from_le_bytes(self.take()?)) }
    fn p<const N: usize>(&mut self) -> R<[f64; N]> {
        let mut a = [0.0; N];
        for x in &mut a {
            *x = self.x()?;
        }
        Ok(a)
    }
    fn list<T>(&mut self, one: impl Fn(&mut Self) -> R<T>) -> R<Vec<T>> {
        // As long as it says, no longer: a list grown item by item keeps up to twice the room.
        let n = self.many()?;
        let mut all = Vec::with_capacity(n.min(self.0.len() / 4));
        for _ in 0..n {
            all.push(one(self)?);
        }
        Ok(all)
    }
    fn ax(&mut self) -> R<Ax> { Ok(Ax { o: self.p()?, z: self.p()?, x: self.p()?, y: self.p()? }) }
    fn knots(&mut self) -> R<Knots> { Ok(Knots { deg: self.n()?, k: self.list(Self::x)? }) }
    fn curve(&mut self) -> R<Option<Curve>> {
        Ok(Some(match self.n()? {
            0 => return Ok(None),
            1 => Curve::Line { p: self.p()?, d: self.p()? },
            2 => Curve::Circle { ax: self.ax()?, r: self.x()? },
            3 => Curve::Ellipse { ax: self.ax()?, a: self.x()?, b: self.x()? },
            4 => Curve::Nurbs(Shared::new(Nurbs { kn: self.knots()?, pw: self.list(Self::p)?, rational: self.b()?, periodic: self.b()?, spans: SpanCache::default() })),
            _ => return Err("a broken packet".into()),
        }))
    }
    fn surface(&mut self) -> R<Surface> {
        let curve = |s: &mut Self| s.curve()?.map(Box::new).ok_or_else(|| "a broken packet".to_string());
        Ok(match self.n()? {
            0 => Surface::Plane(self.ax()?),
            1 => Surface::Cyl(self.ax()?, self.x()?),
            2 => Surface::Cone(self.ax()?, self.x()?, self.x()?),
            3 => Surface::Sphere(self.ax()?, self.x()?),
            4 => Surface::Torus(self.ax()?, self.x()?, self.x()?),
            5 => Surface::Nurbs(Shared::new(NurbsS { ku: self.knots()?, kv: self.knots()?, pw: self.list(Self::p)?, rational: self.b()?, uclosed: self.b()?, vclosed: self.b()?, patches: PatchCache::default() })),
            6 => Surface::Extrusion(curve(self)?, self.p()?),
            7 => Surface::Revolution(curve(self)?, self.p()?, self.p()?),
            _ => return Err("a broken packet".into()),
        })
    }
    fn pcurve(&mut self) -> R<Option<PCurve>> {
        Ok(Some(match self.n()? {
            0 => return Ok(None),
            1 => PCurve::Line { o: self.p()?, d: self.p()? },
            2 => PCurve::Spline { knots: self.list(Self::x)?.into(), poles: self.list(Self::p)?.into() },
            3 => PCurve::Trig { o: self.p()?, d: self.p()?, x: self.p()?, y: self.p()? },
            _ => return Err("a broken packet".into()),
        }))
    }
}

/// Parts of an assembly by their numbers in its file, each as a body or with why it cannot be read.
pub fn write_share(parts: &[(u32, Part)]) -> Vec<u8> {
    let mut o = Out::default();
    o.n(parts.len());
    for (id, part) in parts {
        let (kind, bytes) = match part {
            Part::Read(Ok(g)) => (0, write(g)),
            Part::Read(Err(e)) => (1, e.clone().into_bytes()),
            Part::As(other) => (2, other.to_le_bytes().to_vec()),
        };
        o.n(*id as usize);
        o.n(kind);
        o.n(bytes.len());
        o.b(&bytes);
    }
    o.0
}

pub fn read_share(bytes: &[u8]) -> R<Vec<(u32, Part)>> {
    let s = &mut Src(bytes);
    s.list(|s| {
        let (id, kind, n) = (s.n()? as u32, s.n()?, s.many()?);
        let (one, rest) = s.0.split_at(n);
        s.0 = rest;
        Ok((id, match kind {
            0 => Part::Read(Ok(read(one)?)),
            1 => Part::Read(Err(String::from_utf8_lossy(one).into_owned())),
            _ => Part::As(u32::from_le_bytes(one.try_into().map_err(|_| "a broken packet")?)),
        }))
    })
}

/// A body with the hashes of its faces behind it.
pub fn read_tagged(bytes: &[u8]) -> R<GBrep> {
    let s = &mut Src(bytes);
    let mut g = body(s)?;
    for f in &mut g.faces {
        f.tag = s.n()? as u32;
    }
    if s.0.is_empty() { Ok(g) } else { Err("a broken packet".into()) }
}

pub fn read(bytes: &[u8]) -> R<GBrep> {
    let s = &mut Src(bytes);
    let g = body(s)?;
    if s.0.is_empty() { Ok(g) } else { Err("a broken packet".into()) }
}

fn body(s: &mut Src) -> R<GBrep> {
    let g = GBrep {
        verts: s.list(|s| Ok(GVert { p: s.p()?, tol: s.x()? }))?,
        edges: s.list(|s| {
            let [t0, t1, tol] = s.p()?;
            Ok(GEdge { t0, t1, tol, v0: s.n()?, v1: s.n()?, curve: s.curve()?, pcs: s.list(|s| Ok((s.n()?, s.pcurve()?.ok_or("a broken packet")?, s.pcurve()?)))?.into() })
        })?,
        faces: s.list(|s| Ok(GFace { tag: 0, surf: s.surface()?, rev: s.b()?, tol: s.x()?, wires: s.list(|s| s.list(|s| Ok((s.n()?, s.b()?))))?.into() }))?,
        shells: s.list(|s| s.list(Src::n))?,
        solids: s.list(|s| s.list(Src::n))?,
    };
    let (v, e, f, sh) = (g.verts.len(), g.edges.len(), g.faces.len(), g.shells.len());
    let sound = g.edges.iter().all(|x| x.v0 < v && x.v1 < v && x.pcs.iter().all(|p| p.0 < f))
        && g.faces.iter().flat_map(|x| x.wires.iter().flatten()).all(|u| u.0 < e)
        && g.shells.iter().flatten().all(|&x| x < f)
        && g.solids.iter().flatten().all(|&x| x < sh);
    if sound { Ok(g) } else { Err("a broken packet".into()) }
}
