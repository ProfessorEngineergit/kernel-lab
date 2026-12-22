use super::Profile;
use crate::gbrep::GBrep;
pub fn taper(_: &Profile, _: f64, _: f64) -> Result<GBrep, String> { Err("taper".into()) }
