# Results

One entry per experiment: date, idea, reliability, speedup over OCCT, kept or not, what was learned.
Speedups are geometric means of (OCCT time / bzk time) over cases both get right; times are
medians of up to 5 repetitions of the operation alone.

## 2026-12-06 — Baselines (constructed cases, 69)
- occt-wasm 5.25.1 (OCCT 8 dev, wasm, single thread): 64 pass, 3 fail, 2 unsupported (no
  per-face offset in that build). Fails: `fillet/eats-top-face` (refuses), `shell/rounded-box-t4-r3`
  (refuses: shell thicker than fillet), `split/cylinder-through-axis` (9 faces: lateral face split at
  its seam).
- occt-native 7.6.3 (Ubuntu package): 66 pass, same 3 fails.
- Harness notes: OCCT reuses a triangulation stored in BREP text, so the checker meshes a copy;
  ray-cast reference volumes need ~768² rays per axis on thin parts (error 1e-2 at 256², 1e-3 at 768²).
  NIST CTC-02 as read by OCCT has a face overlapping another (fails the input check): only its
  import case is kept.

## 2026-12-06 — Prototype 1: planar booleans by per-face 2D overlay (kept, for now)
- Idea: for each face of A, the part inside B is the face ∩ (B's cross-section in that face's
  plane). Cross-sections at the plane shifted ±1e-12·size sort out coplanar contact (same/opposite
  side) without special cases. 2D overlays with i_overlay (MIT/Apache-2.0) on one fixed 10 nm grid;
  B-rep rebuilt by welding (5e-8 mm), T-junction splitting, and pairing half-edges around each edge
  (so solids touching along an edge come out as two solids).
- Planar only (line profiles, boxes, transforms, booleans, split). 15/15 supported constructed
  cases pass, including coplanar faces, flush pockets, 1e-5 slivers, edge contact, plane through
  edges.
- Speed, native bzk vs native OCCT 7.6: booleans 14.6x (8 cases), split 5.2x (3).
  vs OCCT wasm: 18.5x and 8.3x — but bzk was native there; wasm vs wasm still to measure.
- Learned: welding tolerance must sit above the 2D snapping grid; the overlay library's adaptive
  scale made snapping depend on the size of the clip polygons (a huge split tool gave 1e-7 slivers);
  one fixed grid for the whole model fixed it. Weak spot: still tolerances (weld, grid), and no
  curves at all.
