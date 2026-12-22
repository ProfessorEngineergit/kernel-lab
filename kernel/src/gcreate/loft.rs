use super::Profile;
use crate::gbrep::GBrep;
pub fn loft(_: &[Profile], _: bool) -> Result<GBrep, String> { Err("loft".into()) }
