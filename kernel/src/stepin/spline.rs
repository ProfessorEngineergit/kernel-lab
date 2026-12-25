use super::*;

pub(super) struct Axis {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub mults: Vec<usize>,
    /// Poles of pieces without length.
    out: Vec<usize>,
}

/// All of a spline's knots are one.
pub(super) const NO_LENGTH: &str = "STEP: spline without length";

impl Axis {
    // Check the compact data against the actual control net before expanding
    // any repetition counts or deriving dimensions from untrusted input.
    // A knot written several times counts with all its multiplicities. More than a continuous
    // curve can have belongs to pieces without length, whose poles are left out (`kept`).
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
        let values = values.iter().map(Imp::num).collect::<R<Vec<f64>>>()?;
        // (Knots that differ by no more than this were one value before they were written.)
        let rounding = (1e-10 * (values[values.len() - 1] - values[0]).abs()).max(1e-20);
        let mut knots: Vec<f64> = Vec::with_capacity(values.len());
        let mut mults: Vec<usize> = Vec::with_capacity(counts.len());
        let mut remaining = poles + degree + 1;
        for (&k, count) in values.iter().zip(counts) {
            if !k.is_finite() || knots.last().is_some_and(|&prev| k < prev - rounding) {
                return Err("STEP: expected increasing finite knots".into());
            }
            let m = Imp::num(count)?;
            if !(1.0..=(degree + 1) as f64).contains(&m) || m.fract() != 0. {
                return Err("STEP: invalid knot multiplicity".into());
            }
            remaining = remaining.checked_sub(m as usize).ok_or("STEP: too many knots")?;
            match (knots.last(), mults.last_mut()) {
                (Some(&prev), Some(last)) if k <= prev => *last += m as usize,
                _ => {
                    knots.push(k);
                    mults.push(m as usize);
                }
            }
        }
        if remaining != 0 {
            return Err("STEP: too few knots".into());
        }
        if knots.len() < 2 {
            return Err(NO_LENGTH.into());
        }
        let (inner, mut before, mut out) = (mults.len() - 1, 0, Vec::new());
        for (i, m) in mults.iter_mut().enumerate() {
            let most = degree + usize::from(i == 0 || i == inner);
            let more = m.saturating_sub(most);
            out.extend(before..before + more);
            before += *m;
            *m -= more;
        }
        Ok(Self { degree, knots, mults, out })
    }

    /// The items, one per pole, without those of pieces without length.
    pub fn kept<T: Clone>(&self, items: &[T]) -> Vec<T> {
        items.iter().enumerate().filter(|(i, _)| !self.out.contains(i)).map(|x| x.1.clone()).collect()
    }

    /// One Bezier piece on [0, long], if its poles are as many as that takes and it is not a point.
    pub fn bezier(degree: &Val, poles: usize, long: f64) -> Option<Self> {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        let d = Imp::num(degree).ok()? as usize;
        let on = *ON.get_or_init(|| std::env::var_os("BZK_NO_BEZIER_KNOTS").is_none());
        (on && poles == d + 1 && long > 1e-7).then(|| Self { degree: d, knots: vec![0.0, long], mults: vec![d + 1; 2], out: Vec::new() })
    }

    /// The knots of a spline given only by the way they are spaced.
    pub fn spaced(degree: &Val, kind: crate::convert::Spacing, poles: usize) -> R<Self> {
        let d = Imp::num(degree)?;
        if !(1.0..=15.0).contains(&d) || d.fract() != 0. {
            return Err("STEP: invalid spline degree".into());
        }
        let (knots, mults) = crate::convert::spaced(kind, d as usize, poles).ok_or("STEP: invalid spline degree")?;
        Ok(Self { degree: d as usize, knots, mults, out: Vec::new() })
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
