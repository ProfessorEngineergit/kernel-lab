use super::*;

fn prefix(value: &Val) -> R<f64> {
    if matches!(value, Val::Null) {
        return Ok(1.);
    }
    Ok(match value.en() {
        Some("EXA") => 1e18,
        Some("PETA") => 1e15,
        Some("TERA") => 1e12,
        Some("GIGA") => 1e9,
        Some("MEGA") => 1e6,
        Some("KILO") => 1e3,
        Some("HECTO") => 1e2,
        Some("DECA") => 1e1,
        Some("DECI") => 1e-1,
        Some("CENTI") => 1e-2,
        Some("MILLI") => 1e-3,
        Some("MICRO") => 1e-6,
        Some("NANO") => 1e-9,
        Some("PICO") => 1e-12,
        Some("FEMTO") => 1e-15,
        Some("ATTO") => 1e-18,
        _ => return Err("STEP: unknown SI prefix".into()),
    })
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Length,
    Angle,
}

fn factor(file: &File, r: &Val, depth: usize) -> R<Option<(Kind, f64)>> {
    if depth > 4 {
        return Err("STEP: nested unit conversion".into());
    }
    let e = r
        .r()
        .and_then(|id| file.get(id))
        .ok_or("STEP: missing unit")?;
    let declared = match (e.has("LENGTH_UNIT"), e.has("PLANE_ANGLE_UNIT")) {
        (true, false) => Some(Kind::Length),
        (false, true) => Some(Kind::Angle),
        (false, false) => None,
        _ => return Err("STEP: ambiguous unit".into()),
    };
    if let Some(si) = e.part("SI_UNIT") {
        let (kind, base) = match si.get(1).and_then(Val::en) {
            Some("METRE") => (Kind::Length, 1000.),
            Some("RADIAN") => (Kind::Angle, 1.),
            _ if declared.is_none() => return Ok(None),
            _ => return Err("STEP: unsupported geometric unit".into()),
        };
        if declared.is_some_and(|d| d != kind) {
            return Err("STEP: inconsistent SI unit".into());
        }
        return Ok(Some((kind, base * prefix(&si[0])?)));
    }
    let Some(kind) = declared else {
        return Ok(None);
    };
    let m = e
        .part("CONVERSION_BASED_UNIT")
        .and_then(|a| a.get(1))
        .and_then(Val::r)
        .and_then(|id| file.get(id))
        .ok_or("STEP: missing unit conversion")?;
    let a = m.part("MEASURE_WITH_UNIT").unwrap_or(m.args());
    let v = a
        .first()
        .and_then(Val::num)
        .ok_or("STEP: missing conversion factor")?;
    let (base_kind, base) = factor(file, a.get(1).ok_or("STEP: missing base unit")?, depth + 1)?
        .ok_or("STEP: unsupported base unit")?;
    let scale = v * base;
    if kind != base_kind || !scale.is_finite() || scale <= 0. {
        return Err("STEP: inconsistent unit conversion".into());
    }
    Ok(Some((kind, scale)))
}

fn context(file: &File, e: &Ent) -> R<(f64, f64)> {
    let Some(g) = e.part("GLOBAL_UNIT_ASSIGNED_CONTEXT") else {
        return Ok((1., 1.));
    };
    let (mut length, mut angle) = (None, None);
    for u in g
        .first()
        .and_then(Val::list)
        .ok_or("STEP: invalid unit assignment")?
    {
        let Some((kind, scale)) = factor(file, u, 0)? else {
            continue;
        };
        let slot = if kind == Kind::Length {
            &mut length
        } else {
            &mut angle
        };
        if slot.replace(scale).is_some_and(|old| old != scale) {
            return Err("STEP: conflicting units in one context".into());
        }
    }
    Ok((length.unwrap_or(1.), angle.unwrap_or(1.)))
}

// A presentation context may precede the solid and use a different scale.
// Each solid definition must have a unique scale across its occurrences.
#[derive(Default)]
pub(super) struct Contexts<'a> {
    selected: Option<(f64, f64)>,
    fallback: Option<&'a Ent>,
    ambiguous: bool,
    assigned: FxMap<u32, (f64, f64)>,
    mixed: bool,
}

impl<'a> Contexts<'a> {
    #[inline]
    pub fn observe(&mut self, file: &File, e: &'a Ent) -> R<()> {
        if e.has("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
            self.ambiguous |= self.fallback.is_some();
            self.fallback = Some(e);
        }
        if !matches!(
            e.name(),
            "ADVANCED_BREP_SHAPE_REPRESENTATION"
                | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
                | "SHAPE_REPRESENTATION"
        ) {
            return Ok(());
        }
        self.representation(file, e)
    }

    fn representation(&mut self, file: &File, e: &Ent) -> R<()> {
        let args = e.args();
        let Some(items) = args.get(1).and_then(Val::list) else {
            return Ok(());
        };
        let mut solids = items
            .iter()
            .filter_map(Val::r)
            .filter(|&id| {
                file.get(id)
                    .is_some_and(|item| item.name() == "MANIFOLD_SOLID_BREP")
            })
            .peekable();
        if solids.peek().is_none() {
            return Ok(());
        }
        let scale = representation_units(file, e)?;
        for id in solids {
            if self
                .assigned
                .insert(id, scale)
                .is_some_and(|old| old != scale)
            {
                return Err("STEP: conflicting units for one solid".into());
            }
        }
        self.mixed |= self.selected.replace(scale).is_some_and(|old| old != scale);
        Ok(())
    }

    pub fn resolve(self, file: &File, solids: usize) -> R<(f64, f64)> {
        if self.mixed {
            return Err("STEP: mixed solid units outside assembly".into());
        }
        if self.ambiguous && self.assigned.len() != solids {
            return Err("STEP: ambiguous solid context".into());
        }
        if let Some(scale) = self.selected {
            return Ok(scale);
        }
        self.fallback.map_or(Ok((1., 1.)), |e| context(file, e))
    }
}

pub(super) fn representation_units(file: &File, rep: &Ent) -> R<(f64, f64)> {
    let ctx = rep
        .args()
        .get(2)
        .and_then(Val::r)
        .and_then(|id| file.get(id))
        .ok_or("STEP: missing representation context")?;
    context(file, ctx)
}
