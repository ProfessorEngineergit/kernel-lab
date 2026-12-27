//! What one reading of a solid has worked out and the next need not work out again: a file whose edges
//! lie off its faces is read up to five times, each time with most of the same curves on the same faces.
use crate::fxhash::FxMap;
use crate::geom::{Curve, Knots, Nurbs, PCurve, Surface};
use std::{any::Any, cell::RefCell};

/// Everything a result depends on, to the last bit, as 128 bits.
#[derive(Clone, Copy)]
pub(super) struct Key([u64; 2]);

impl Key {
    pub(super) fn new(what: u64) -> Key {
        Key([0x243f_6a88_85a3_08d3, 0x1319_8a2e_0370_7344]).word(what)
    }

    pub(super) fn word(self, w: u64) -> Key {
        let mix = |x: u64, k: u64| {
            let m = u128::from(x) * u128::from(k);
            m as u64 ^ (m >> 64) as u64
        };
        let [a, b] = self.0;
        Key([mix(a ^ w, 0x9e37_79b9_7f4a_7c15).wrapping_add(b.rotate_left(23)), mix(b ^ w.rotate_left(32), 0xd6e8_feb8_6659_fd93).wrapping_add(a)])
    }

    pub(super) fn nums(self, x: &[f64]) -> Key {
        x.iter().fold(self.word(x.len() as u64), |k, v| k.word(v.to_bits()))
    }

    fn knots(self, k: &Knots) -> Key {
        self.word(k.deg as u64).nums(&k.k)
    }

    fn nurbs(self, n: &Nurbs) -> Key {
        n.pw.iter().fold(self.knots(&n.kn).word(u64::from(n.rational) << 1 | u64::from(n.periodic)), |k, p| k.nums(p))
    }

    pub(super) fn curve(self, c: &Curve) -> Key {
        match c {
            Curve::Line { p, d } => self.word(1).nums(p).nums(d),
            Curve::Circle { ax, r } => self.word(2).nums(&ax.o).nums(&ax.x).nums(&ax.y).nums(&ax.z).nums(&[*r]),
            Curve::Ellipse { ax, a, b } => self.word(3).nums(&ax.o).nums(&ax.x).nums(&ax.y).nums(&ax.z).nums(&[*a, *b]),
            Curve::Nurbs(n) => self.word(4).nurbs(n),
        }
    }

    pub(super) fn surface(self, s: &Surface) -> Key {
        let (n, ax, x) = match s {
            Surface::Plane(ax) => (1, ax, [0.0; 2]),
            Surface::Cyl(ax, r) => (2, ax, [*r, 0.0]),
            Surface::Cone(ax, r, a) => (3, ax, [*r, *a]),
            Surface::Sphere(ax, r) => (4, ax, [*r, 0.0]),
            Surface::Torus(ax, a, b) => (5, ax, [*a, *b]),
            Surface::Nurbs(n) => {
                let flags = u64::from(n.rational) << 2 | u64::from(n.uclosed) << 1 | u64::from(n.vclosed);
                return n.pw.iter().fold(self.word(6).knots(&n.ku).knots(&n.kv).word(flags), |k, p| k.nums(p));
            }
            Surface::Extrusion(c, d) => return self.word(7).curve(c).nums(d),
            Surface::Revolution(c, o, a) => return self.word(8).curve(c).nums(o).nums(a),
        };
        self.word(n).nums(&ax.o).nums(&ax.x).nums(&ax.y).nums(&ax.z).nums(&x)
    }

    pub(super) fn pcurve(self, c: &PCurve) -> Key {
        match c {
            PCurve::Line { o, d } => self.word(1).nums(o).nums(d),
            PCurve::Spline { knots, poles } => poles.iter().fold(self.word(2).nums(knots), |k, p| k.nums(p)),
            other => format!("{other:?}").bytes().fold(self.word(3), |k, b| k.word(u64::from(b))),
        }
    }
}

#[derive(Default)]
pub(super) struct Known(RefCell<FxMap<[u64; 2], Box<dyn Any>>>);

impl Known {
    /// What `make` gives, worked out once for each key.
    pub(super) fn get<T: Clone + 'static>(&self, key: Key, make: impl FnOnce() -> T) -> T {
        if let Some(x) = self.0.borrow().get(&key.0).and_then(|x| x.downcast_ref::<T>()) {
            return x.clone();
        }
        let x = make();
        if !crate::budget::env_on!("BZK_NO_KNOWN") {
            self.0.borrow_mut().insert(key.0, Box::new(x.clone()));
        }
        x
    }
}
