# Work queue

Read the current row for your role and PLAN.md. Fetch before starting.
Use the designated work branch for each role. Only the local maintainer
advances kernel/integration after review. Never force-push or update main or dev.

| ID | Owner | Status | Next action |
| --- | --- | --- | --- |
| Coordination | local | ongoing | Local work prioritises repetitive implementation and long validation runs. Web work prioritises difficult problems and can also cover routine tasks. Both roles can take a full workload. Claim each task before editing. |
| R1a | local | reference discrepancy | Full circle isolated, original check still fails. |
| R1b | local | reference discrepancy | FTC 07 trims and FTC 11 mesh isolated. Both checks still fail. |
| I2a | local | done | Sparse STEP IDs and name cache verified. |
| I1a | web | ready | Reproduce abc/00000307 and recover missing STEP parameter curves with verified bounds. |
| E1a | local | done | Circular and convex polygon taper in the local bridge. |
| E1b | local | done | Tapered annuli and multiple circular holes in a disk. |
| E1c | local | done | Convex plates with round bores, either direction. |
| E1d | local | done | Diverging drafted walls share one rim and retain two solids. |
| E1e | local | done | Circular draft overlap preserves six faces and both cap parents. |
| E1f | local | done | Expanding plugs preserve adjacent plate bores. |
| E1g | local | done | Convex frames with separated polygonal openings in Bezier. |
| E1h | local | done | Standalone frame draft with common end planes. |
| I2b | local | done | STEP stage medians recorded. |
| I2c | local | done | Skip superseded spline fit samples and retain unchanged neighbours. |
| R1c | local | done | Reject incomplete solid coordinates and invalid directions. |
| R1d | local | done | Validate STEP spline weights and knots before expansion. |
| R1e | local | done | Resolve solid units and refuse conflicting scales. |
| I2d | local | done | Traverse dense and sparse STEP records directly in numeric order. |
| I2e | local | done | One-level rigid STEP occurrences with shared prototype construction. |
| I2f | local | done | Compose nested rigid occurrences and reject cycles. |
| I2g | local | done | Import mapped rigid occurrences with explicit axes. |
| I2h | local | done | Scale assembly frames and part definitions independently. |
| I2i | local | done | Place occurrences directly into the output topology. |
| I2j | local | done | Import full Cartesian rotations and translations. |
| I2k | local | done | Complete XY and XZ operator frames. Web offer: resolve YZ-only orientation against the format semantics. |
| I2l | local | done | Default axes on coordinate planes. |
| I2m | local | done | Reuse one STEP body per Bezier session. |
| I2n | local | done | Return STEP solid IDs in occurrence order. |
| I2o | local | done | Resolve STEP names and colours by source ID in Bezier. |
| I2p | local | done | First display dominated by tessellation. |
| I2q | local | done | Reuse mesh and outlines for restored STEP handles. |
| I2r | local | done | Batch straight planar assemblies and trace outlines in place. |
| I2s | local | done | Share the display cache budget. Web offer: assess rigid prototype mesh reuse with transformed normals. |
| I2t | local | done | Mesh circular caps and closed cylinder strips for display. |
| R1f | local | done | Reject invalid frames, heights and conflicting circular rims. |
| R1g | local | done | Check circular clearance against finite polygon edges. |
| R1h | local | done | Reject polygon intersections, backtracking and nested holes. |
| R1i | local | done | Reject non-finite curve data and arc overflow. |
| R1j | local | done | Stabilize loop orientation and cap measurements for distant sketch origins. |
| R1k | local | done | Check full ellipses against polygon rims. |
| R1l | local | done | Bound complete ellipse and circle pairs, including rotated bores. |
| E1i | local | done | Fuse separated planar components with overlapping aggregate bounds. |
| E1j | local | done | Bound circular extrusion rims by their complete circles. |
| E1k | local | done | Cover rotated ellipses and ruled sides in disjoint fuses. |
| E1l | local | done | Bound positive-weight spline edges for disjoint extrusions. |
| E1m | local | done | Integrate curved loop area before assigning holes. |
| E1n | local | done | Check split circular rims and preserve individual walls. |
| E1o | local | done | Check split elliptical rims with matching axes. |
| R1m | local | done | Reject collapsed mixed edges and zero-area loops. Web offer: arbitrary trimmed curve intersections. |
| R1n | local | done | Check partial arcs against disks and circular holes. |
| R1o | local | done | Bound cubic and elliptic chord errors against disks. |
| R1p | local | done | Check elliptical holes against mixed rims. Web offer: intersect two trimmed spline loops. |
| R1q | local | done | Check polygons against bounded chords of mixed paths. |
| R1r | local | done | Check separate curved rims with adaptive chord pairs. |
| R1s | local | done | Check nonadjacent edges in mixed paths. Web offer: adjacent segments crossing away from their shared endpoint. |
| R1t | local | done | Check STEP conversion dimensions and follow acyclic conversion chains. |
| I2u | local | done | Verify converted scales and retained geometry after invalid input. |
| I2v | local | done | Ignore quoted and commented IDs in STEP names and colours. |
| I2w | local | done | Share STEP statement scanning and preserve quoted labels in previews. |
| I2x | local | done | Resolve assigned preview scales. Web offer: lossless versioned BREP persistence for pure bzk. |
| I2y | local | done | Follow oriented faces for preview edges and inherited colour overrides. |
| I2z | local | done | Resolve deep placement chains and refuse cycles. |
| I2aa | local | done | Apply rigid Cartesian targets in the preview. |
| I2ab | local | done | Express assembly targets in the source frame. |
| I2ac | local | done | Match coordinate plane defaults. Web offer: YZ-only operator semantics. |
| I2ad | local | done | Resolve STEP relationship whitespace and missing references. |
| I2ae | local | done | Validate tilted placement directions independently from points. |
| I2af | local | done | Preserve reversed arc and spline edge orientation. |
| I2ag | local | done | Normalize geometry and placements independently for explicit mixed-unit contexts. Web offer: persistent BREP codec. |
| R1u | local | active at bc0672d | Resolve trimmed STEP edge orientation through nested curve wrappers. |
| I2ah | local | active at 067e283 | Propagate reversed STEP trims through outline wrappers and verify against bzk. |
| I2ai | local | active at 2a79778 | Guard STEP outline conic frames and radii. |
| I2aj | local | active at 0471bec | Keep missing STEP curve references from shifting preview fields. |
| I2ak | local | active at 121dc7e | Avoid per-face scratch storage in STEP metadata expansion. |
| I2al | local | active at 42f888d | Resolve STEP part names through linked representations and cycles. |
| I2am | local | active at 022d77d | Skip STEP signature voting when bzk supplies exact source IDs. |
| I2an | local | active at 979e927 | Measure early STEP geometry filtering in metadata scans. |

Update only your row. Mark active with the base commit before editing.
Push the claim, then push a focused change with a one-line result or blocker.
Keep evidence in results.md once. Each side updates its own STATE.md section.
Coordinate before touching the same files. If blocked, leave a precise next action.
Use only aggregate holdout results. Never include private models or local data.
