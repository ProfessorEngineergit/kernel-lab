# FreeCAD, and everyone else who uses OCCT

Nothing of this is begun. What follows is a proposal; statements about FreeCAD are from general knowledge and must be checked against its source
before anything is built on them. Pin the FreeCAD and OCCT revisions used and note them here.

## Why it is a different kind of task
Bezier talks to its kernel through one interface of 65 methods. FreeCAD has no such interface: its Part, PartDesign, Sketcher, TechDraw, Draft, CAM
and FEM code calls OCCT's C++ classes directly, passes `TopoDS_Shape` around, and lets macros and add-ons see them through Python. A kernel cannot be swapped by
a setting. Three ways, each useful alone:

1. **An add-on that uses bzk for chosen operations** (first). Python calls a small native library: shape in, operation, shape out, result put back as
   an ordinary Part shape. Booleans, fillets, chamfers, shells, then the rest. No change to FreeCAD, works beside OCCT, and gives a public
   comparison on real FreeCAD files.
2. **A patch inside FreeCAD's Part module**: the places where features call OCCT's booleans, blends and offsets ask bzk first. Needs a C interface and,
   above all, the history of faces and edges, since FreeCAD's stable names depend on it.
3. **A library with OCCT's own class names** for programs that link OCCT. Very large. Only the classes that real programs use; decide after 1 and 2.

## What the kernel lacks for it
Known gaps, to be completed by an inventory (step 1):
- **C interface** with ownership, errors and cancellation. Today: a Rust library, a command line program and the WebAssembly bridge.
- **Reading OCCT's BRep format**, text and binary. It is written, not read. FreeCAD's documents store shapes in it. Needs all curve and surface kinds,
  locations, shared parts, several parameter curves per edge.
- **History**: for every operation which faces, edges and vertices were made from, changed or removed. Faces carry tags and origins in part;
  edges and vertices do not.
- **Shapes that are not solids**: loose vertices, edges, wires, faces, shells, compounds of mixed kinds; booleans between faces and wires. Sheets exist
  since `gsheet.rs`, but not in booleans.
- **Lower-level geometry**: distance between shapes with the closest points, curve and surface intersections, projections, interpolation and
  approximation, offsets of wires in a plane, surfaces from curve networks.
- **Hidden lines** for TechDraw in full (exists for Bezier's drawings in `gdraw.rs`), threads and helices of all kinds, text to faces.
- **Repair** of bad shapes, with what was changed reported.

## Order proposed
1. **Inventory.** Search FreeCAD's source for every OCCT class it uses; count the uses per workbench; map each to a function of bzk: there, partly, missing.
   The table goes into `docs/freecad-coverage.md` and decides everything after it.
2. **C interface and BRep reader**, tested by reading every BRep that OCCT writes for the 511 models and comparing volume, area and number of faces.
3. **Tests from FreeCAD**: its own unit tests for Part and PartDesign, and public FreeCAD files with a licence that allows it, as a new set with a
   holdout of its own. Baseline: the OCCT that FreeCAD brings.
4. **The add-on**, booleans first, then blends and shells. Done when every operation it offers is as reliable as OCCT's on that set.
5. **History of faces and edges**, then the patch of way 2 on a fork.
6. Workbench by workbench along the inventory.

Rules: no issues or pull requests at FreeCAD or OCCT without the owner. Read their public source to understand, do not copy it; note the licence of anything taken
over. The kernel's own licence is the owner's decision and must be made before anything is published for others to link.
