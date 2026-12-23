use super::*;

pub(super) struct Axis {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub mults: Vec<usize>,
}

impl Axis {
    // Check the compact data against the actual control net before expanding
    // any repetition counts or deriving dimensions from untrusted input.
    pub fn read(degree: &Val, counts: &Val, values: &Val, poles: usize) -> R<Self> {
        let d = Imp::num(degree)?;
        if !(1.0..=15.0).contains(&d) || d.fract() != 0. || poles <= d as usize {
            return Err("STEP: invalid spline degree".into());
        }
        let degree = d as usize;
        let counts = counts.list().ok_or("STEP: missing multiplicities")?;
        let values = values.list().ok_or("STEP: missing knots")?;
        if values.len() < 2 || values.len() != counts.len() {
            return Err("STEP: inconsistent spline knots".into());
        }
        let mut knots = Vec::with_capacity(values.len());
        let mut mults = Vec::with_capacity(counts.len());
        let mut remaining = poles + degree + 1;
        for (i, (value, count)) in values.iter().zip(counts).enumerate() {
            let k = Imp::num(value)?;
            if !k.is_finite() || knots.last().is_some_and(|&prev| k < prev) {
                return Err("STEP: expected increasing finite knots".into());
            }
            let m = Imp::num(count)?;
            // One knot written several times instead of once with its multiplicity.
            if knots.last() == Some(&k) {
                let more = (1.0..=16.0).contains(&m) && m.fract() == 0.;
                let last = mults.last_mut().filter(|_| more).ok_or("STEP: invalid knot multiplicity")?;
                *last += m as usize;
                remaining = remaining.checked_sub(m as usize).ok_or("STEP: too many knots")?;
                continue;
            }
            let max = degree + usize::from(i == 0 || i + 1 == values.len());
            if !(1.0..=max as f64).contains(&m) || m.fract() != 0. {
                return Err("STEP: invalid knot multiplicity".into());
            }
            remaining = remaining
                .checked_sub(m as usize)
                .ok_or("STEP: too many knots")?;
            knots.push(k);
            mults.push(m as usize);
        }
        if remaining != 0 {
            return Err("STEP: too few knots".into());
        }
        let inner = mults.len().saturating_sub(1);
        if knots.len() < 2 || mults.iter().enumerate().any(|(i, &m)| m > degree + usize::from(i == 0 || i == inner)) {
            return Err("STEP: invalid knot multiplicity".into());
        }
        Ok(Self {
            degree,
            knots,
            mults,
        })
    }

    /// The knots of a spline given only by the way they are spaced.
    pub fn spaced(degree: &Val, kind: crate::convert::Spacing, poles: usize) -> R<Self> {
        let d = Imp::num(degree)?;
        if !(1.0..=15.0).contains(&d) || d.fract() != 0. {
            return Err("STEP: invalid spline degree".into());
        }
        let (knots, mults) = crate::convert::spaced(kind, d as usize, poles).ok_or("STEP: invalid spline degree")?;
        Ok(Self { degree: d as usize, knots, mults })
    }

    /// Whether knots lie beyond the ends of the domain.
    pub fn runs_on(&self) -> bool {
        self.mults.first() != Some(&(self.degree + 1)) || self.mults.last() != Some(&(self.degree + 1))
    }

    pub fn expanded(&self) -> Knots {
        Knots::from_mults(self.degree, &self.knots, &self.mults)
    }
}

pub(super) fn weights(v: &Val, poles: usize) -> R<Vec<f64>> {
    let row = v
        .list()
        .filter(|r| r.len() == poles)
        .ok_or("STEP: expected one weight per pole")?;
    row.iter()
        .map(|x| {
            x.num()
                .filter(|w| w.is_finite() && *w > 0.)
                .ok_or_else(|| "STEP: invalid spline weight".into())
        })
        .collect()
}
