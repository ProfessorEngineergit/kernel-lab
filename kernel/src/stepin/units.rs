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

fn conversion(m: &Ent, kind: Kind) -> R<(f64, u32)> {
    let (expected, other) = match kind {
        Kind::Length => ("LENGTH_MEASURE_WITH_UNIT", "PLANE_ANGLE_MEASURE_WITH_UNIT"),
        Kind::Angle => ("PLANE_ANGLE_MEASURE_WITH_UNIT", "LENGTH_MEASURE_WITH_UNIT"),
    };
    if m.has(other) {
        return Err("STEP: inconsistent measure dimension".into());
    }
    let args = m.part("MEASURE_WITH_UNIT").or_else(|| m.part(expected));
    let Some([value, unit]) = args else {
        return Err("STEP: invalid conversion measure".into());
    };
    // A generic numeric accessor would erase the value's dimension.
    let number = match value {
        Val::Typed(name, values) => {
            let valid = match kind {
                Kind::Length => matches!(
                    &**name,
                    "LENGTH_MEASURE" | "POSITIVE_LENGTH_MEASURE" | "NON_NEGATIVE_LENGTH_MEASURE"
                ),
                Kind::Angle => matches!(
                    &**name,
                    "PLANE_ANGLE_MEASURE" | "POSITIVE_PLANE_ANGLE_MEASURE"
                ),
            };
            let [Val::Num(v)] = values.as_slice() else {
                return Err("STEP: invalid typed conversion factor".into());
            };
            if !valid {
                return Err("STEP: inconsistent conversion value".into());
            }
            *v
        }
        Val::Num(v) => *v,
        _ => return Err("STEP: missing conversion factor".into()),
    };
    if !number.is_finite() || number <= 0. {
        return Err("STEP: invalid conversion factor".into());
    }
    Ok((number, unit.r().ok_or("STEP: missing base unit")?))
}

fn factor(file: &File, r: &Val) -> R<Option<(Kind, f64)>> {
    let mut id = r.r().ok_or("STEP: missing unit")?;
    let mut seen = std::collections::HashSet::new();
    let mut factors = Vec::<f64>::new();
    let mut required = None;
    loop {
        let e = file.get(id).ok_or("STEP: missing unit")?;
        let declared = match (e.has("LENGTH_UNIT"), e.has("PLANE_ANGLE_UNIT")) {
            (true, false) => Some(Kind::Length),
            (false, true) => Some(Kind::Angle),
            (false, false) => None,
            _ => return Err("STEP: ambiguous unit".into()),
        };
        if let Some(si) = e.part("SI_UNIT") {
            if e.has("CONVERSION_BASED_UNIT") {
                return Err("STEP: conflicting unit scale sources".into());
            }
            let (kind, base) = match si.get(1).and_then(Val::en) {
                Some("METRE") => (Kind::Length, 1000.),
                Some("RADIAN") => (Kind::Angle, 1.),
                _ if declared.is_none() && required.is_none() => return Ok(None),
                _ => return Err("STEP: unsupported geometric unit".into()),
            };
            if declared.is_some_and(|d| d != kind) {
                return Err("STEP: inconsistent SI unit".into());
            }
            if required.is_some_and(|expected| expected != kind) {
                return Err("STEP: inconsistent base unit".into());
            }
            // Apply the innermost conversion first, preserving rounding order.
            let mut scale = base * prefix(&si[0])?;
            for v in factors.into_iter().rev() {
                scale *= v;
                if !scale.is_finite() || scale <= 0. {
                    return Err("STEP: invalid converted scale".into());
                }
            }
            return Ok(Some((kind, scale)));
        }
        let Some(kind) = declared else {
            if required.is_some() {
                return Err("STEP: unsupported base unit".into());
            }
            return Ok(None);
        };
        if required.is_some_and(|expected| expected != kind) {
            return Err("STEP: inconsistent conversion dimension".into());
        }
        if !seen.insert(id) {
            return Err("STEP: cyclic unit conversion".into());
        }
        let m = e
            .part("CONVERSION_BASED_UNIT")
            .and_then(|a| a.get(1))
            .and_then(Val::r)
            .and_then(|id| file.get(id))
            .ok_or("STEP: missing unit conversion")?;
        let (v, next) = conversion(m, kind)?;
        factors.push(v);
        required = Some(kind);
        id = next;
    }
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
        let Some((kind, scale)) = factor(file, u)? else {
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
                    .is_some_and(|item| matches!(item.name(), "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"))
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
