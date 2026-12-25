# Loft and sweep with options

`loft` and `sweep` are as they were. New beside them: `loft_with`, `sweep_with`, `joined`, `edge_path`
(kernel/src/gcreate: lofted.rs, carry.rs, join.rs, path.rs; shared parts skin.rs, blend.rs, fit.rs).

## Rust

```rust
use bzk::gcreate::*;                                   // P3 = [f64; 3]

pub enum Seg3 {                                        // a segment of a path, guide or centre line
    Line { a: P3, b: P3 },
    Arc { a: P3, m: P3, b: P3 },                       // through three points
    Circle { c: P3, n: P3, r: f64 },
    Ellipse { c: P3, a: P3, b: P3, from: f64, turn: f64 },   // c + a cos t + b sin t
    Spline { poles: Vec<P3> },                         // cubic Bezier pieces, 3n + 1 poles
}
pub fn edge_path(g: &GBrep, e: usize) -> Result<Vec<Seg3>, String>;      // an edge of a solid

pub enum LoftSection<'a> {
    Profile(&'a Profile),
    Face(&'a GBrep, usize),                            // a flat face of a solid
    Point(P3),                                         // only the first or the last
}
pub enum LoftEnd<'a> {                                 // k: strength, > 0, 1 is a good start
    Free,                                              // default
    Square(f64),                                       // k: square to the outline's plane
    Angle(f64, f64),                                   // radians to that (+ outwards going on), k
    Along(&'a dyn Fn(P3) -> P3, f64),                  // a direction at each point of the outline, k
    Tangent(f64),                                      // k: goes on the faces beside a `Face` section
    Plane(P3, f64),                                    // at a point: round, tangent to the plane with this normal, k
    Straight(f64),                                     // at a point: like a cone, k
}
#[derive(Default)]
pub struct LoftOptions<'a> {
    pub ruled: bool, pub start: LoftEnd<'a>, pub end: LoftEnd<'a>,
    pub guides: Vec<Vec<Seg3>>,                        // each touches every outline within 1e-6
    pub keep_shape: bool,                              // guides turn and scale the outline as a whole
    pub centre: Option<Vec<Seg3>>,                     // centre line
    pub closed: bool,                                  // back to the first outline
}
pub fn loft_with(sections: &[LoftSection], o: &LoftOptions) -> Result<GBrep, String>;

pub struct SweepOptions {                              // Default: no twist, scale 1, no guide
    pub twist: f64,                                    // radians over the whole path, even along it
    pub scale: f64,                                    // size at the end, even along it
    pub guide: Option<Vec<Seg3>>,                      // the outline keeps facing it
    pub guide_scales: bool,                            // and grows with the distance to it
}
pub fn sweep_with(profile: &Profile, path: &[Seg3], o: &SweepOptions) -> Result<GBrep, String>;

/// The solid g with `made`, a loft or sweep from its flat faces `on`, sewn to it there.
pub fn joined(g: &GBrep, on: &[usize], made: &GBrep) -> Result<GBrep, String>;
```

All errors are sentences for the user; bzk-run prints them after `unsupported`.

## bzk-run

Angles in degrees. `profile` is the known `P ox oy oz nx ny nz xx xy xz nloops loop..`; `path` is
`W n seg..` with the segments

    l ax ay az bx by bz | a (start, middle, end) | c centre normal r | s n poles
    e centre a b from turn            (from, turn in radians)
    E shape x y z                     (the edge of a shape nearest to the point)

    loftWith ruled closed keep n section.. start end nguides path.. centre [path]
      section   profile | T x y z | F shape x y z          (F: the flat face at the point)
      start/end free | square k | angle deg k | along x y z k | tangent k | plane nx ny nz k | straight k
      ruled, closed, keep, centre: 0 or 1
    sweepWith profile path twist scale guide [path scales]  (guide, scales: 0 or 1)
    joinAt a b n x y z ..             (shape b, made on the faces of shape a at the n points)

A square block, a loft on from its top face to a circle, both in one:

    extrude P 0 0 0 0 0 1 1 0 0 1 4 l -8 -5 8 -5 l 8 -5 8 5 l 8 5 -8 5 l -8 5 -8 -5 5 0
    loftWith 0 0 0 2 F 0 3 1 5 P 0 0 15 0 0 1 1 0 0 1 1 c 0 0 4 tangent 1 free 0 0
    joinAt 0 1 1 3 1 5

## What they mean

- **Heights.** An outline's height is the root mean square way of its points from the one before; the
  strength multiplies the speed there. Without directions one polynomial runs through up to 9 outlines (as
  `loft`), with them a twice differentiable cubic spline; two outlines and one direction give a parabola.
- **Which way out.** An outline faces the next one. A `Face` with a direction leaves the solid unless the
  next outline clearly lies behind it; a profile whose plane holds the way to the next goes along its normal.
- **Corners.** With `Angle` and `Tangent` the direction at a corner is the one both walls beside it share.
- **Guides** are followed evenly by length between the outlines they touch, and move the outline least:
  one guide stretches it towards itself, the far side stays (at a corner: only that corner and its two sides
  move); two opposite ones stretch only between them; two beside each other and three or more give an affine
  map, what is left is shared out along the outline. A side more than 166 degrees wide without a guide stays.
  With `keep_shape` one or two guides turn and scale the outline as a whole (one: about its far side).
- **Centre line.** Each outline is taken in the frame carried along the line; where the curvature jumps,
  the walls get an edge.
- **Sweep.** The outline may lie anywhere on the path. The frame is carried without twist (exact on lines
  and plane arcs). On a closed path that is not flat it comes back turned: that is taken back evenly.
- **Surfaces.** Planes, cylinders, cones, tori, extrusions and surfaces of revolution where they are exact,
  else splines of degree 7 along the way fitted to 1e-8 (typically 8 to 45 poles per wall along the path,
  2 across for a straight side, 48 round a full circle).
- **joined** keeps all surfaces and makes the rims one; walls that go on in the same plane or cylinder
  become one face. It works where `fuse` refuses (below).

## Tests

`create_loft_with.rs`, `create_sweep_with.rs`, `create_join.rs`: volumes against closed forms or integrals
made in the test (cubics solved by hand, Simpson over sections, the flux through ruled walls, area times
the path's length for sweeps, 1e-7 to 1e-12), points of the guides on the walls (1e-7), normals along the
seam against the faces of the solid (1e-7), the carried frame against one carried by reflections in the test.

Random runs (bzk-run and bench/tools/brepcheck; rectangles, slots, circles and polygons):

| kind | runs | valid | refused |
|---|--:|--:|--:|
| directions at the ends, 2 to 3 outlines | 90 | 88 | 2 |
| 2 to 3 outlines into a point, straight or round | 60 | 55 | 5 |
| 1 to 4 guides | 90 | 90 | 0 |
| closed, 3 to 7 outlines | 90 | 87 | 3 |
| sweeps: splines and polylines in space, twist, scale | 225 | 214 | 11 |
| sweep with a guide | 90 | 90 | 0 |
| tangent from a face, with holes and draft | 75 | 75 | 0 |

Every volume of a sweep is the outline's area times the path's length (and the scale's mean square) to 1e-7.
Refusals: walls that fold or cross, paths that bend inside the outline, outlines turned against each other.

OCCT's self-interference test was run on all but the sweeps after the first 25: clean, apart from about one
tip in nine, where it reports the face itself. Without the last 0.1 % before the tip the same faces are
clean: the collapsed edge is what it stumbles over.

## Next operations, through bzk-run

- cut, intersect, fuse with a box crossing the walls: all 22 shapes tried (every kind) give valid solids, volumes
  add up to 1e-11 or better. (One first box touched the end of a pipe exactly: refused, as a touching contact.)
- fillet and chamfer (r = 1) of a rim edge: all valid. On a joined solid: fillets of edges beside the seam and
  shells valid. The seam itself: valid between planes; refused where a box goes on in a loft to a circle ("a run ends
  in a rounded corner"), and rightly where the loft is tangent ("the edge is not convex").
- **fuse** of a loft that starts tangent or square with the solid it starts from: 20 of 75 random ones refused,
  "degenerate mesh contact": the walls go on in each other and the caps coincide. Simplest: a box 16 x 10 x 5 and
  a loft square from its top to a square 10 x 10 (the walls y = -5 and 5 coincide; refused after 4 s).
  `joinAt` does all of these; the app should use it for a loft or sweep that starts at a face.

## Beside OCCT 7.6

| | OCCT | here |
|---|---|---|
| straight pipe path of lines and arcs in space, circle and rectangle | MakePipe, same volume | same |
| corners between lines | MakePipe: invalid solid, a third of the volume; MakePipeShell with right corners: valid | valid, exact |
| rectangle along two cubics in space | volume off by 4e-7 (fitted) | 1e-9 |
| loft to a point, straight | same volume | same, cone and planes exact |
| point, square, point, smooth | same volume | same |
| directions at the ends, strength, tangent to faces, guides, centre line, closed | ThruSections has none of these | |

Volumes: OCCT's integration (GProp, also `tools/tightvol`) takes an extrusion of a spline as one polynomial and
was up to 1.4 % off on closed lofts whose walls are such extrusions; Gauss points per knot span of the same
OCCT surfaces give this kernel's value to 1e-9.

## Tried and dropped, and what does not work

- Guides that shift the outline at first (one guide moves all of it): a guide into a tip folded the walls. The map
  with the far side fixed replaced it.
- A free tip after two or more outlines: the polynomial can shoot through zero before the tip. It is refused with the
  advice to end straight, not changed silently, so that a dragged point never jumps to another shape.
- Two outlines that look at each other sideways (a handle between two faces) with directions only: point to point the
  outline shrinks to nothing half way. Refused; a centre line, or an outline in the middle, does it.
- Holes cannot run into a point. Closed lofts take no guides, directions or centre line. Guides and `ruled` exclude
  each other. A twist, scale or guide of a sweep does not go round a sharp corner. A centre line has no corners.
- A circle under a twist is still a spline wall (`torus2` in 39 poles) although the twist does not show: a circle
  about the path with twist only is not recognised.
