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
| I1a | web | done | Spline pole edges: 307 +6 passes, 1216/1920/4286 import (reference mesh failures as in OCCT). Holdout +18, no new failures. |
| I1b | web | done | Threads and edges off their faces read: 209 of 211 development models. Refused: ctc_02, ctc_05. |
| B1w | web | paused | Near misses in turned booleans (307, 2862, 3047, 220, ftc_10, 746) need a tolerant exact section. See results.md. |
| B1c | web | active (base f0b8160) | Contact, freeform section, speed of booleans and splits; shells whose walls meet; solids from sketches (gcreate). Files: gxsect.rs, gfree.rs, gbool.rs, gsplit.rs, gcreate*, gshell*. |
| E2 | web | active (base f0b8160) | Face edits on general solids: offset, draft, remove, with neighbours extended. New file gedit.rs; wiring in bin/bzk-run.rs (face_op, corner_op, draft). |
| F1 | web | active (base 5b88e1b) | Blends: concave edges, runs over tangent edges, ends on slanted and curved faces, linear radius. Files: gfillet*, gapart.rs, gcheck.rs. |
| Z1 | web | active | Bezier adapter and bridge (`bezier-adapter/`, taken over from codex/kern 4e02d78 and rewritten on the general B-rep), checked with Bezier's own suite and browser tests. |
| I1c | web | active (base 5b88e1b) | STEP import of files not seen before; IGES import with sewing (new files iges*). Files: step*, stepin/*, stepout*, tess.rs, gmass.rs. |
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
| R1u | local | done | Compose STEP trim and edge direction. Web offer: validate trim bounds against edge endpoints and reparameterize reversed swept bases. |
| I2ah | local | done | Follow trim direction in outlines and quarter-sector imports. |
| I2ai | local | done | Check conic frames, radii and viewport coordinates. |
| I2aj | local | done | Keep incomplete references out of spline and arc previews. |
| I2ak | local | done | Expand placed colours directly into a lazy buffer. |
| I2al | local | done | Resolve linked product names with deterministic ties. |
| I2am | local | done | Skip signature voting for source-addressed metadata. |
| I2an | local | done | Discard geometry prefilters without a consistent development-file gain. |
| I2ao | local | done | Resolve rooted STEP style overrides in reference order. Web offer: extend occurrence IDs for context-dependent styling. |
| I2ap | local | done | Read named surface colours and validate RGB components. |
| I2aq | local | done | Separate rendering colours from related surface properties. |
| R1v | local | done | Reject empty shells, missing orientations and incomplete topology. |
| I2ar | local | done | Verify recovery and the kept shape after malformed STEP imports. |
| I2as | local | done | Apply STEP colours per shell and inherit oriented shell styles. |
| I2at | local | done | Visit oriented shell topology once, including cycles. |
| I2au | local | done | Preview shared polygon rims. Web offer: construct validated solid topology from faceted STEP shells. |
| R1w | local | done | Reject incomplete analytic records, cyclic offsets and mixed files containing unsupported solid kinds. |
| I2av | local | done | Verify retained STEP imports after invalid analytic records. |
| R1x | local | done | Validate rigid motion inputs and reject point overflow. |
| R1y | local | done | Keep shared corners within one body serial. |
| E1p | local | done | Sweep a section along a connected straight chain. Web offer: curved spine frames and section transport. |
| R1z | local | done | Validate loft, revolution and wrap frames. |
| R1aa | local | done | Respect chord and tangent limits on conic outlines within the sampling budget. |
| I2aw | local | done | Verify restored, selected and reversed STEP outline ranges. |
| R1ab | local | done | Reject invalid STEP radii and explicit placement axes. |
| I2ax | local | done | Check retained STEP bodies after bad imports. |
| R1ac | local | done | Bound cubic spline chord and tangent error. |
| R1ad | local | done | Preserve internal knots in polynomial outlines. Web offer: rational and periodic NURBS bounds. |
| I2ay | local | done | Compare development STEP outlines at two resolutions. |
| I2az | local | done | Retain exact preview vertices and refuse inconsistent arcs. |
| I2ba | local | done | Reuse local traces across representations. |
| E1q | local | done | Check edited pockets on imported blocks and STEP round trips. |
| E1r | local | done | Verify transformed STEP pockets, volume and centre. |
| R1ae | local | done | Preserve explicit STEP voids and check host membership. Web offer: certify intersecting and nested cavity boundaries. |
| I2bb | local | done | Reuse hollow prototypes for mapped occurrences. |
| E1s | local | done | Check pockets on resized STEP supports. |
| R1af | local | done | Compare both naming orders and grounded references against OCCT WASM. |
| I2bc | local | done | Check retained cavity groups, units and colours. |
| I2bd | local | done | Copy STEP files directly as bytes. |
| I2be | local | done | Write a product per named solid with optional RGB style. |
| I2bf | local | done | Decode X2 and X4 label escapes and literal backslashes once. |
| I2bg | local | done | Resolve independent STEP products alongside located parts. |
| I2bh | local | done | Verify mixed product names, colours, spacing and cached bodies. |
| I2bi | local | done | Use common occurrence labels for generic SOLID products. |
| E1t | local | done | Check six targeted through cuts on STEP stacks. |
| R1ag | local | done | Compose partition, edit and compound face history. |
| R1ah | local | done | Keep void shell boundaries on both sides of partitions. |
| R1ai | local | done | Map moved and retained faces back to the original body. |
| R1aj | local | done | Resolve original tool faces when combining partitioned STEP bodies. |
| B1a0 | local | done | Resolve aligned equal-section blocks with interleaved ends. Web offer: general coincident surface intersections. |
| E1u | local | done | Keep targeted pockets on joined STEP solids through overlap edits. |
| B1a1 | local | done | Share block validation for paired booleans and check both split orders. |
| E1v | local | done | Check blind pockets on reversed STEP unions at two depths. |
| R1ak | local | done | Keep visible faces selectable with hidden neighbours. |
| R1al | local | done | Find the drawn part for pull previews by its original face names. |
| R1am | local | done | Map parent edge and face picks to extracted solids for direct edits. |
| R1an | local | done | Reuse native parent maps across whole-piece selections. |

Update only your row. Mark active with the base commit before editing.
Push the claim, then push a focused change with a one-line result or blocker.
Keep evidence in results.md once. Each side updates its own STATE.md section.
Coordinate before touching the same files. If blocked, leave a precise next action.
Use only aggregate holdout results. Never include private models or local data.
