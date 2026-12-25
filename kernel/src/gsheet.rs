//! Faces that bound no volume. A sheet is a `GBrep` whose shells belong to no solid; an edge that
//! only one of its faces uses is open. Faces of a solid or a sheet become a solid by thickening
//! (`thicken`).

mod thick;

pub use thick::thicken;
