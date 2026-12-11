//! Prints, per STEP file, the counts of face surface kinds and edge curve kinds.
use bzk::geom::{Curve, Surface};
fn main() {
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).unwrap();
        match bzk::stepin::import(&bytes) {
            Err(e) => println!("{path} import-error {e}"),
            Ok(g) => {
                let mut s = [0usize; 9];
                for f in &g.faces {
                    let k = match &f.surf { Surface::Plane(_) => 0, Surface::Cyl(..) => 1, Surface::Cone(..) => 2, Surface::Sphere(..) => 3, Surface::Torus(..) => 4, Surface::Nurbs(_) => 5, Surface::Extrusion(..) => 6, Surface::Revolution(..) => 7 };
                    s[k] += 1;
                }
                let mut c = [0usize; 4];
                for e in &g.edges {
                    if let Some(cv) = &e.curve {
                        let k = match cv { Curve::Line { .. } => 0, Curve::Circle { .. } => 1, Curve::Ellipse { .. } => 2, _ => 3 };
                        c[k] += 1;
                    }
                }
                println!("{path} faces plane {} cyl {} cone {} sphere {} torus {} nurbs {} extr {} rev {} | edges line {} circle {} ellipse {} other {}", s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7], c[0], c[1], c[2], c[3]);
            }
        }
    }
}
