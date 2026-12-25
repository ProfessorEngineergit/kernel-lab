# Blends with options

`blend`, `blend_any`, `chamfer` and `blend_linear` are as they were. New beside them in kernel/src/gfillet.rs:
`blend_with` (sizes that change along a run, other sections) and `blend_faces` (between two faces that share no
edge). Their work is done in kernel/src/gfillet_chain (shape.rs: sections and laws; with.rs: the runs) and
kernel/src/gfillet/faces.rs.

## Rust

```rust
use bzk::gfillet::*;                                   // P3 = [f64; 3]

pub enum Size {                                        // a round's radius, a chamfer's distance from the edge
    Constant(f64),
    Linear(Vec<(P3, f64)>),                            // places on the run with their sizes, even in between
    Smooth(Vec<(P3, f64)>),                            // the same, going over smoothly
}
pub enum Section {
    Round,                                             // the ball's arc
    Curvature,                                         // goes over into both faces with their curvature (G2)
    Conic(f64),                                        // rho, 0.05 to 0.95
    Chamfer,
}
pub struct RunBlend { pub edges: Vec<usize>, pub size: Size, pub section: Section }

pub fn blend_with(g: &GBrep, blends: &[RunBlend]) -> Result<GBrep, String>;

/// A blend between the faces a and b, which share no edge.
pub fn blend_faces(g: &GBrep, a: usize, b: usize, size: f64, section: Section) -> Result<GBrep, String>;
```

All errors are sentences for the user; bzk-run prints them after `unsupported`.

## bzk-run

    filletWith shape n blend..
      blend     section size m x y z ..                (m edges, each the nearest to its point)
      section   round | curvature | conic rho | chamfer
      size      constant r | linear k x y z r .. | smooth k x y z r ..     (k places with their sizes)
    filletFaces shape section size x y z x y z          (the two faces at the points)

A plate with a round corner, its upper rim rounded with a radius from 1 over 4 back to 1.5:

    1 1e12 1 2
    extrude P 0 0 0 0 0 1 1 0 0 1 5 l 0 0 40 0 l 40 0 40 20 a 40 20 37.07106781 27.07106781 30 30 l 30 30 0 30 l 0 30 0 0 20 0
    filletWith 0 1 round smooth 3 40 0 20 1 37.07106781 27.07106781 20 4 0 30 20 1.5 1 20 30 20

The step in the corner of a bar goes under a round of 5:

    1 1e12 1 2
    extrude P 0 0 0 0 0 1 1 0 0 1 6 l 0 0 30 0 l 30 0 30 18 l 30 18 28 18 l 28 18 28 20 l 28 20 0 20 l 0 20 0 0 25 0
    filletFaces 0 round 5 30 9 12 12 20 12

## What they mean

- **Runs.** An edge stands for its whole run: all edges that go on in it smoothly, lines, arcs, ellipses and
  splines, open or closed, convex or concave. Several blends in one call may each have their own size and
  section, as long as no two meet in a corner.
- **Size.** Whatever the section, both contact lines are those of the ball of this radius. So the faces and edges
  beside a blend stay the same when its section changes, a size that fits as a round fits as any section,
  and a changing size means the same for all. (With the contacts at a given distance instead, a size would mean
  another curve on faces that meet at another angle.) A chamfer's contacts lie its size away from the edge on
  either side.
- **Curvature.** A curve of degree 5 over the ball's contacts. At each contact its curvature is the face's own in
  the direction of the section. In the middle it bends more than the ball: at a right angle its middle lies
  0.234 r from either face, the ball's 0.293 r.
- **Conic.** rho is how far its middle lies on the way from the chord to where the tangents meet: 0.5 a
  parabola, less flatter (an ellipse), more further into the corner (a hyperbola). Tangent to the faces, not
  with their curvature. At a right angle rho 0.414 is the ball's arc.
- **Places.** Two or more points on the run, on a closed one or more; within 1e-3 of the part's size of
  the run, taken to the nearest point on it. The size goes by the length along the run. Beyond the outermost
  places of an open run it stays as it is; a closed run goes round from the last to the first. `Smooth`: a
  monotone cubic (slopes by Fritsch and Butland), so between two places the size never leaves
  their range; level at an open run's outermost places and wherever the size turns back.
- **The changing round** has in each section across the edge the arc of the ball of just that size: the
  radius measured at a place is the one given. `blend_linear` takes the envelope of the moving ball instead,
  whose sections tilt by the change of the radius; the volumes differ by its square (0.2 % of what a radius
  from 1 to 4 over 40 takes off).
- **Surfaces.** Where the size stays: cylinders, tori, planes and cones as `blend` makes them, for the other
  sections extrusions and surfaces of revolution of the exact section. A run is divided at the places
  given. Everything else is fitted by splines, exact across, to 1e-9 of the part's size along.
- **Between two faces.** What lies between them and within the ball's reach is taken away (`gedit::remove`), the
  faces go on until they meet, and that edge is blended. The result counts only if both contact lines lie on
  the two faces as they were, so it is the ball's own: it touches both and passes over the rest. A groove
  or an undercut that lies there is filled as well. An old round or a chamfer between the faces is
  replaced by the new one.
- **The seam of a loft** and other edges whose blend runs out over a sharp corner: the blend ends in as many walls
  as its section crosses there. This holds for `blend` too.

## Refused, each with its reason

- blends with options that meet in a corner of three or more edges, or two of them in one (the ordinary round
  and chamfer do that with `blend`);
- sizes at places over a turn of the run that is only nearly smooth, or for edges of several runs;
- a ball that does not fit: larger than the bend of the edge on the inner side, or reaching over the end of a
  face;
- `Curvature` where a face beside the run changes its curvature between two edges on it;
- faces whose surfaces do not meet, or meet only beyond the ball's reach;
- what `gedit::remove` cannot take away; of rounds and chamfers on freeform rims it refuses many.

## Tests

`blend_with.rs`, `blend_faces.rs`, `blend_seams.rs`: on constructed parts against integrals made in the
test (the section's area times the length round the bend, sections cut off by slanted walls, sectors
between tangent planes along a loft's seam), contacts, normals and the middle of the section at places along
the run, curvatures on both sides of the contact lines. OCCT's round with the same radii at 41 places gives the
same volume to 1e-5 of what is taken off.
