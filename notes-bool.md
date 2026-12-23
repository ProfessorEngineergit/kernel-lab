# Booleans, plane splits, twelve holes: models not tuned on (2026-12-23)

Material: the third development set (dev3) and variations of the corpus programs on every
development model (other plane positions and directions, random turns up to 60 degrees, quarter
turns about a main axis, shifted copies, holes along each axis with other radii and places). The
variations found most of what follows: a model that passes its own cases fails close by them.

## What changed

Each item can be switched off by the variable in brackets.

1. **Edge against freeform face by enclosure** [BZK_NO_CURVE_HITS]. The crossings of an edge with a
   spline surface were the sign changes of the signed distance to the nearest point, sampled. On a
   surface whose nearest point jumps (threads, rounded profiles) a crossing was missed. Now the
   curve and the surface are split into enclosed pieces; a pair is dropped when its boxes are apart,
   counted once when the pair is proven to meet exactly once, else split on.
   abc/3948 cut-12-holes.
2. **Nearest point on a freeform face by enclosure** [BZK_NO_FOOT_COVER]. The grid search over the
   whole surface took the neighbouring turn of a thread for the nearest one. dev2/790 cut-12-holes.
3. **Every turn the boundary reaches** [BZK_NO_FAR_TURNS]. A point's angle was compared with a
   face's boundary only as it is and one turn to either side. A helical strip on a cylinder can have
   parameters many turns away: every point was then outside it, crossings did not pair, and the mesh
   path took over or failed. This was the largest single cause on threaded parts (abc/785 five
   variations, dev2/790, dev3/2765 in part).
4. **Rounds counted once** [BZK_NO_ROUND_OFF]. The distance to a traced closed branch left out the
   piece from its last sample to its first; seeds found there traced the same round again and the
   copies "nearly met". The closing piece now counts, and it must be as straight as other steps.
5. **No step onto a near branch** [BZK_NO_HALF_STEP]. Where two branches pass each other closely the
   tracer could step across to the other one going the same way. Where the surfaces are nearly
   parallel the curve half way must now run along with the step, else the step is halved.
6. **A pair of pieces is settled only by a curve that runs through it** [BZK_NO_CURVE_THROUGH]. It
   counted as settled when a traced curve passed within its size; a second branch closer than that
   (the turns of two threads) was lost and showed up as "a crossing off the intersection curves".
   Whole turns of closed surfaces are taken into account.
7. **Near branches matter only inside the faces' boxes** [BZK_NO_CLEAR_INSIDE].
8. **Branch end beside a boundary** [BZK_NO_END_BY_PAIR]. A branch that runs on within the margin of
   the boundary it has just left could not be placed. If the crossing's other side is inside, this
   side is outside.
9. **Two crossings within rounding are a touch** [BZK_NO_TOUCH_PAIR]. An edge tangent to a plane
   (the end of an ellipse's axis, a wall tangent to a bore) gave two crossings some 1e-8 apart and
   was refused as grazing. dev3/3424 pocket-in-face, dev3/1824 boss-on-face and pocket-in-face.
10. **Edge tolerance covers its parameter curves between samples** [BZK_NO_WIDER_TOL]. A new edge's
    tolerance is measured at samples; the final check samples elsewhere and refused deviations of
    1e-7 to 1e-6. Up to 1e-6 (and 1e-7 of the size) the tolerance is now raised to what was measured.
11. **Dome split along its seam** [BZK_NO_SEAM_ON_CUT]. A plane through the pole of a sphere or the
    apex of a cone that also holds the face's seam: the sides around the pole were not worked out
    because the plane meets the pole's edge at its ends.
12. **Accuracy asked where it matters** [BZK_NO_LOCAL_TOL]. The overlay refuses solids whose edges
    lie too far off their faces; it now looks only at edges that can meet the other solid. No corpus
    case turned on this alone.
13. **Plane through the pole of a sphere at an angle** [BZK_NO_POLE_BRANCHES]. The section comes to
    the pole twice, at two angles; both branches were given to one vertex and refused as a branch
    point. Each now goes to the change of side at its own angle. dev2/2562 split-oblique.

## Learned

- Exact paths fail closed: every item above first showed as a refusal in the exact section, then
  either as a slow success of the mesh path or as an unrelated message from it. The first line to
  read is the exact section's, not the final one.
- A test that only checks the volume does not notice a lost exact path: the coil test in
  `kernel/tests/step_turns.rs` passes without item 3 through the mesh path, and fails without it
  only with BZK_EXACT_ONLY=1.
- Volumes of the pieces of an imprecise solid differ from the whole by 1e-5 and more (abc/1255,
  abc/3904, dev2/900). OCCT's pieces differ by the same amounts: it is the input's gaps.

## Not solved

- A plane through the point a spline surface is drawn together to (dev2/1042 at mid x), a spline
  surface that touches itself on the plane (dev2/1672 at mid x).
- Two edges that cross within 1e-5 at size 500 (abc/2862 turned by one of the random angles).
- Splits refused because the solid's own gaps move the volume by more than 1e-6 (abc/4211,
  dev2/2684, dev2/790 at other planes).
- dev3/152, 682, 1159, 2391 fuse-turned-copy: valid solids by BRepCheck whose sliver faces the
  checker's mesh does not close; OCCT's results fail the same check. dev3/2543: BRepCheck's test of
  a void, as described in results.md.
