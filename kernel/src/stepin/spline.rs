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
            if !k.is_finite() || knots.last().is_some_and(|&prev| k <= prev) {
                return Err("STEP: expected strictly increasing finite knots".into());
            }
            let m = Imp::num(count)?;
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
        Ok(Self {
            degree,
            knots,
            mults,
        })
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
