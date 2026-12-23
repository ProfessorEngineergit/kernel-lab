//! A full circle turned about its own diameter. It sweeps the sphere twice, and the normal turns
//! over at the poles, so the surface alone does not say which side of the sphere is meant: that
//! depends on the half of the circle the face lies on. The file tells it by the circle's trim or
//! by the parameter curves of the face's edges; without either the half around the circle's
//! start is taken.

use super::*;

fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TURNED_CIRCLE").is_none())
}

impl<'a> Imp<'a> {
    /// The sphere, and whether its normal is opposite to that of `s`, the surface `r` of the face
    /// with these bounds.
    pub(super) fn turned_circle(&self, s: &Surface, r: &Val, bounds: &Val) -> Option<(Surface, bool)> {
        let Surface::Revolution(c, o, a) = s else { return None };
        let Curve::Circle { ax, r: rad } = &**c else { return None };
        let z = unit(*a);
        let w = sub(ax.o, *o);
        if !on() || !(len(cross(w, z)) <= 1e-9 * rad) || !(dot(ax.z, z).abs() <= 1e-9) {
            return None;
        }
        // Away from the axis in the circle's plane.
        let e = unit(cross(z, ax.z));
        let away = |p: P3| dot(sub(p, ax.o), e) / rad;
        let p = self.trim_middle(r).or_else(|| self.on_face(r, bounds).map(|v| c.at(v))).filter(|&p| away(p).abs() > 1e-3);
        let p = p.or_else(|| [0.0, 0.5 * PI].map(|v| c.at(v)).into_iter().find(|&p| away(p).abs() > 1e-3))?;
        let x = mul(e, away(p).signum());
        let (_, dv) = c.d1(dot(x, ax.y).atan2(dot(x, ax.x)));
        let n = cross(cross(z, x), dv);
        Some((Surface::Sphere(Ax { o: ax.o, z, x, y: cross(z, x) }, *rad), dot(n, x) < 0.0))
    }

    /// The middle of the arc, where the circle is trimmed by parameters.
    fn trim_middle(&self, r: &Val) -> Option<P3> {
        let e = self.ent(self.ent(r).ok()?.args().get(1)?).ok()?;
        let a = e.part("TRIMMED_CURVE")?;
        let basis = self.ent(a.get(1)?).ok().filter(|b| b.name() == "CIRCLE")?;
        let at = |v: &Val| v.list()?.iter().find(|x| matches!(x, Val::Num(_) | Val::Typed(..)))?.num();
        let (t0, t1) = (at(a.get(2)?)? * self.ang, at(a.get(3)?)? * self.ang);
        // Against the circle where the sense is false: from the second trim to the first.
        let (t0, t1) = if a.get(4)?.flag()? { (t0, t1) } else { (t1, t0) };
        Some(self.basis_curve(basis).ok()?.at(t0 + 0.5 * (t1 - t0).rem_euclid(TAU)))
    }

    /// A place on the turned circle that an edge of the face passes, by its parameter curve.
    fn on_face(&self, r: &Val, bounds: &Val) -> Option<f64> {
        let ent = |v: &Val| self.ent(v).ok();
        if ent(ent(r)?.args().get(1)?)?.name() != "CIRCLE" {
            return None;
        }
        let id = r.r()?;
        for b in bounds.list()? {
            let b = ent(b)?;
            let b = b.part("FACE_OUTER_BOUND").or_else(|| b.part("FACE_BOUND"))?;
            let Some(uses) = ent(b.get(1)?)?.part("EDGE_LOOP").and_then(|l| l.get(1)?.list()) else { continue };
            for u in uses {
                let e = ent(ent(u)?.part("ORIENTED_EDGE")?.get(3)?)?;
                let c = ent(e.part("EDGE_CURVE")?.get(3)?)?;
                let Some(ps) = c.part("SURFACE_CURVE").or_else(|| c.part("SEAM_CURVE")).and_then(|c| c.get(2)?.list()) else { continue };
                for p in ps {
                    let p = ent(p)?.args();
                    if p.get(1).and_then(Val::r) != Some(id) {
                        continue;
                    }
                    if let Some(v) = p.get(2).and_then(|d| self.height(ent(d)?.args().get(1)?.list()?.first()?)) {
                        return Some(v * self.ang);
                    }
                }
            }
        }
        None
    }

    /// The second parameter somewhere along a curve in the parameter plane.
    fn height(&self, r: &Val) -> Option<f64> {
        let second = |r: &Val| self.ent(r).ok()?.args().get(1)?.list()?.get(1)?.num();
        let c = self.ent(r).ok()?;
        if c.name() == "LINE" {
            let d = self.ent(self.ent(c.args().get(2)?).ok()?.args().get(1)?).ok()?;
            let d = d.args().get(1)?.list()?.get(1)?.num()?;
            return if d.abs() < 1e-9 { second(c.args().get(1)?) } else { None };
        }
        let poles = SPLINE_CURVES.iter().find_map(|(n, _)| c.part(n).filter(|a| a.len() >= 6).and_then(|a| a[2].list()))
            .or_else(|| c.part("B_SPLINE_CURVE")?.get(1)?.list())?;
        let vs = poles.iter().map(second).collect::<Option<Vec<f64>>>()?;
        (!vs.is_empty()).then(|| vs.iter().sum::<f64>() / vs.len() as f64)
    }
}
