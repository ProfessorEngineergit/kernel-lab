# State


**Going on in a new session or account: read `handover/README.md` first.**

**Last full check: c53cea0** (letters hollowed): 455 unit tests; 7293 cases, none lost and 34 won since 24.12., 140 counted wrong
(124 on 31 unclean files, results.md at the end), 17 refused that OCCT solves. Unseen models:
1424 of OCCT's 1457, 184 of its 243 failures, 41 of 1700 counted wrong, 51 refused. Bezier's suite 1912 of 1912, the adapter's 131 of
131. WebAssembly: the same
verdict as native on all 7293. Browser suite: 541 of 554, 2 skipped; of the 11 failures only two are bzk's alone, `import-leave.spec.ts`,
whose file is read before the test can answer (passes with 2700 boxes in place of 700; to change in Bezier). The kernel to measure stays 4e011ed.

## Web work — B1c, branch claude/busy-johnson-gca21j

WASM is measured warm with `node --expose-gc src/run.ts --driver lab-wasm-warm` (bench/). Numbers and
experiments in results.md; `node src/run.ts --resume` continues an interrupted run; `BENCH_SET=dev2` is the second
development set (99 fresh ABC models).

### The Linux machine for measuring (a session of its own)
It measures, the kernel is worked on in `claude/busy-johnson-gca21j` only. In `bench/`: `bash machine.sh setup`, then
`bash machine.sh try`, then `bash machine.sh occt` (hours, with nothing else running): OCCT's times do not depend on
our kernel and stay good. Cases and checks are not changed until then. `measure`, the kernel's half: **ready to measure: yes**
(2026-12-26, the kernel of 4e011ed, which `setup` builds whatever has been committed since); fetch and run `setup` again first, then `measure`, then `report`. `measure` waits until the machine is quiet. FreeCAD and Bezier:
install, write down the versions, and which OCCT FreeCAD brings.

### 2026-12-25, test machine
A machine for timings is set up: hardware, versions, how to build and a check with 31 cases in `bench/MACHINE.md`. Of ABC only 244 of 500 models are there: NYU is under
maintenance, `corpus/fetch.py` falls back to a second source that holds the same files, but not all. Runs need
`--ids ../corpus/_cache/<set>-cases.txt` until then. Next on it: `python3 corpus/fetch.py` again when NYU is back, then the clean timings.
Measured on 2026-12-26 for the 4427 cases whose models are there, OCCT and kernel: `bench/results/machine-2026-12-26.md`. Open: the rest, when NYU is back.

### Final checks (newest first)
- 2026-12-26, later: 60 fresh foreign files (741 to 800, 353 edits): ours 281, OCCT 245, none of ours invalid. A pulled round changes
  its radius (`gedit::pull`, used by the adapter). The slowest push 12.9 -> 1.9 s. 419 unit tests, 7293 cases: none worse;
  Bezier's suite 1912 of 1912, the adapter's own 131 of 131.
  Shells of foreign files are up to three times as fast (`gshell_hollow.rs::parts`, results.md). Next: rows of edits on fresh files
  from 801 on, then 3227, 3278, 3510 and 8181 (still over 1 s).
- 2026-12-26, after the kernel to measure: removing faces by all cells of the gap, rounds that run out, slight turns, planes shared by
  fine arcs. 415 unit tests; 7293 cases: none worse; user-like edits on foreign models that only OCCT did: 27 removals and
  20 blends of them solved (end of results.md). Next: the same on fresh files (741 and up), then slow steps.
- The kernel to measure: 414 unit tests pass; 0 of 7293 cases differ from the state before the last speed-up (cec4a72),
  and that one lost nothing against 4c166b9; 4723 kept modelling programs give the same solids byte for byte.
- Bezier's suite 1912 of 1912 with bzk, its browser suite without a test that only bzk fails (both just before cec4a72).
- Unseen models: 1424 of OCCT's 1457 (97.7 %), 181 of the 243 it fails, 40 of 1700 counted wrong, 55 refused.
- Every kept modelling history also runs turned, far from the origin, small and large (`bench/tools/fuzz/motions.py`):
  no wrong solid, about 25 of 1900 programs are refused in one position and solved in another (results.md).
- New since: blends and edits whose boundaries touch share the point (`gtouch.rs`), shells whose walls end level
  (`gshell_level.rs`), and a check that no blend changes anything out of its reach (`gfillet.rs::settled`).
- **Next:** the times of the Linux machine into BENCHMARKS.md (`machine.sh report`); then the gaps on foreign models:
  splits, meshes and STEP of unclean files, shells, pushes; then the breadth of PLAN.md.

### 2026-12-25, evening
Blade roots and ribs done: see the end of results.md (531 + 674 + 788 cases and 397 unit tests clean). Next: full
comparison (7293 cases) of this commit with c30b09b, then Bezier's suite and browser suite, WebAssembly, unseen models.

### 2026-12-25, night
- Rounds and chamfers where walls, rims and floors of pockets and bosses meet: 746 systematic programs, all solved,
  all valid (tests/histories/pockets.txt holds 20). Face boxes hold arcs between samples.
- Faces without a volume: thicken, sew, fill, STEP of surface models (kernel/src/gsheet, docs/sheets.md). Not in the
  Bezier adapter yet.
- 396 unit tests pass. Next: rounds at the foot of lofted blades (24 narrow faces round a sharp trailing edge:
  refused after 6 to 20 s, OCCT 0.2 s), then the full comparison of 7293 cases for booleans with the new boxes.

### 2026-12-25, evening
- Rounds and chamfers all along pointed outlines (`gfillet_chain/crease.rs`): 540 of the 545 that OCCT solves on 674 programs of our own, 43 more beyond it, none
  invalid. Histories in `kernel/tests/histories/outlines.txt`. Lofts go on smoothly where all outlines do.
- 2416 (fused, twelve holes) is valid again; the other newly wrong ones of the last comparison have the volume they had.
- 374 unit tests pass; fillets and chamfers of the four development sets are unchanged against the build before.
- **Open:** lofted blades of many short pieces are refused, and slowly (13 to 20 s, see results.md).
- **Next:** merge faces without volume (branch wt/sheet9); then an optimised build over all sets, Bezier's suite, the holdout, clean timings.

### 2026-12-25, night
- The import of 98 more foreign files is merged; nuts, bosses with holes, pockets at the end of a spline face and mirrored copies go (results.md, last entry).
- Everyday models (nut, bottle, impeller, knurl, honeycomb, enclosure ...) are a test: `kernel/tests/histories/everyday.txt`.
- **Running:** comparison of 5591a4b over all four sets (so far 14 more solved, two removals lost and solved again since), whole unit suite, faces without volume (branch wt/sheet9).
- **Next:** user-like blends on fresh files, Bezier's suite and the holdout with the final build, clean timings, `BENCHMARKS.md`.

### 2026-12-25
- Blends meet in a corner of any three faces, also beside curved walls (`gfillet_chain/meet.rs`, `about.rs`); faces are moved with their rounds made
  again (`gunround.rs`); flat faces move past the solid's arrangement (`gedit/cells.rs`); freeform touches in booleans.
- Regressions of these against the last clean run: blends (four sets) and face edits (four sets), nothing lost. Two cases of model 1486 count as wrong
  because of how its reference is read (results.md).
- User-like edits on 200 foreign files, bzk / OCCT: shell 65/42 of 128, draft 82/51 of 103, push 98/83 of 128, bore 83/76 of 113, chamfer 95/80 of 127, fillet 212/193 of 254, removal 62/109 of 116. OCCT's
  pushes are mostly empty bodies and most of its extra removals the unchanged solid (results.md). Scripts are not in the repository.
- **Running:** the same on 200 more files; face-edit regression of 2ef85ea; the import of the remaining foreign files (branch wt/imp8, not merged).
- **Next:** merge the import, whole unit suite, optimised build over all sets, holdout, Bezier's suite, clean timings, `BENCHMARKS.md`.

### 2026-12-24, night
- STEP files of other systems: of 8383 public files in none of the sets 97.7 % import sound (92.9 % before); 189 are left, 29 of them without a solid (results.md).
- Volumes that the file itself does not settle are marked in the results (`openReference`), and count as failed as before.
- Booleans and splits on 350 random public models, checked by volume balance: about 30 of 1700 operations refused or wrong. Blends, shells and face edits on 200 more: table in results.md.
- New: gaps closed by the faces around them (`gfill.rs`), blends larger than the face beside them (`gfillet_cut/narrow.rs`), shells opened at a wall that goes all the way
  round, bosses kept whole beside fillets and chamfers, lofts with holes. Wrong removals and offsets are refused or right now.
- 299 unit tests, among them 139 whole modelling histories. Regression i1 against a7cce5c (7293 cases): 50 changed, 49 right before and after, `too-big` fixed after it.
- **Next:** blends beside a wall that reaches the face's border (cut the blend's body behind the wall), changing sections that do not converge (3303, 3594, 3079), then a
  holdout run, Bezier's suite with this kernel, clean timings on an idle machine and `BENCHMARKS.md`.

### 2026-12-24, evening
- 284 unit tests, among them 136 whole modelling histories. Bezier's suite (1912) and the adapter's (123) passed with the kernel of this morning.
- Holdout (build n24, 1700): 1573 pass, 37 wrong, 90 refused; 1401 of the 1457 that OCCT solves (96 %), 172 of its 243 failures, 21.1x geo. mean.
- New: blends whose section changes are cut with a body of their own (`gfillet_chain/tool.rs`), shells with several openings side by side
  (`gshell.rs::one_by_one`), one piece of a round taken away (`gunround.rs`), a check against collars at concave fillets (`gfillet_cut.rs::covered`).
- Regression of 8caaa94 (build n28, 7293 cases): none lost. Shells whose walls would touch are refused now (`gshell_check.rs::apart`).
- 280 fresh histories: two invalid shells (walls that touch), refused now; about 3 % of the steps are refused where OCCT gives something, more where OCCT gives nothing.
- New: one face of a pocket, slot, groove or hole can be taken away (`gcavity.rs`); a groove cut by a round tool is one face (`gunify.rs::over_seams`).
- New: blends exactly as large as a face has room for leave no face without width (`gnarrow.rs`); two blends along one wall that would have to go round a
  corner as separate bodies are refused (`gfillet_cut.rs`); a wider second step in `overlay.rs::side_of`.
- Regression n30 (7293 cases): one lost (abc 2920), fixed after it; one wrong one right. Bezier's suite with ef0e0b1: 1912 of 1912, adapter 123 of 123.
- Regression n31 (029176c, 7293 cases): 2920 right again; dev4 1269 pocket newly counted as wrong, the same solid as OCCT's.
- Browser suite: no test left that passes with OCCT and fails with bzk (three fail with both here, see results.md).
- **Next:** on an idle
  machine the clean timings and the holdout, then `BENCHMARKS.md`. Open cases are listed in results.md.

### 2026-12-24
- 270 unit tests pass, among them 110 whole modelling histories whose volume agrees with OCCT's (`kernel/tests/histories.rs`).
- **Bezier's own suite with this kernel (a4179cc) and nothing else: 1912 of 1912**, the adapter's tests 123 of 123. The browser suite runs against it.
- 60 fresh modelling histories (600 steps, `bench/tools/fuzz/history_fuzz.py`, seed 31): bzk makes 493, OCCT 456; 8 only OCCT, 45 only
  bzk; no invalid result; 10.7x.
- Regression over all four sets (7293 cases), 8ff3fb0 against the build before: nothing lost, 4 wrong ones right.
- New: larger rounds end at smaller ones, fillets at a foot over a hole, removals whose gap ends on several faces (`gedit.rs::join_over`,
  `flat_over`), checks against blends and holes that are too large. The ways of a blend are described in DESIGN.md.
- Tools: `BZK_CHECK_PCURVES=1` in the runner says which parameter curves do not lie on their edges; `bench/tools/facecrash` finds the
  face on which OCCT's checker crashes; `bench/src/benchmarks.cjs` writes the tables for BENCHMARKS.md.
- **Running:** optimised build a4179cc over the holdout and all sets. **Next step:** on an idle machine clean timings, bzk and OCCT, native and WASM,
  then `BENCHMARKS.md`. After that: blends with a changing section (left: 11.30.3, 22.39.7, 41.9.7; sections that jump: 42.33.4, 13.9.7), the six open removals in results.md,
  then the repository's clean-up (PLAN.md phase 5; the licence is the owner's choice).

### 2026-12-23
- **Merged into this branch:** booleans, shells (`gshell_hollow.rs`, `gshell_free.rs`), blends along any smooth edge (`gfillet_chain/free.rs`),
  STEP repair, IGES (`iges.rs`). 239 unit tests pass (before the last import change, whose output is byte-identical on three files).
- | native, against native OCCT 7.6 | solved of OCCT's | of OCCT's failures | wrong | refused | geo. mean |
  |---|---|---|---|---|---|
  | dev (2013) | 1696/1714 | 221/299 | 25 | 71 | 19.0x |
  | dev2 (1809) | 1554/1571 | 169/238 | 13 | 73 | 15.3x |
  | dev3 (1731) | 1401/1432 | 216/299 | 46 | 68 | 20.8x |
  | holdout (1700) | 1389/1457 | 158/243 | 38 | 115 | 20.2x |
  Tables by category at the end of results.md. Below 10x: drafts and concave blends (5x to 9x). Totals are lowest for import (3x to 7x) and drafts.
- Third development set dev3: 93 fresh models, 1731 cases (`BENCH_SET=dev3`, fetched with `python3 corpus/fetch.py --dev3`).
- Fourth development set dev4: 100 fresh models, all import valid, 1740 cases (`BENCH_SET=dev4`, fetched with
  `python3 corpus/fetch.py --dev4`); first run 1578 pass, 65 wrong, 97 refused; OCCT still
  running on it, 943 of its first 992 solved here too. Most wrong ones come from files whose volume is no number: it depends on the point of
  integration in OCCT's reading (`bench/tools/refspread`, results.md).
- Blends now meet older rounds (run out in a point), go on over turns up to 0.1 rad where they cannot end; imports move far origins next to the faces.
  Next: chamfer and end cases on dev4 (2753, 4024, 3452, 3743), then full regression with the LTO build, holdout, bridge rebuild with `bz.sh`-style run
  of Bezier's suite, clean timings native and WASM, BENCHMARKS.md.
- Checks repaired for all kernels (results.md): blends judged over their whole run, mesh complaints confirmed at finer meshes, missed volumes
  measured a second time along the edges (`bench/tools/edgevol`, `bench/results/edge-refs.json`).
- **Bezier's own suite passes with bzk alone: 1912 of 1912**, the adapter's own tests 123 of 123. Run it:
  `bench/bezier/test.sh <bezier checkout>` (public main 784182a, `pnpm install`, `git apply bench/bezier/use-bzk.patch`). One test's pitch and
  one line of Bezier's picking are changed in the patch, reasons in results.md.
- The app in a real browser: `VITE_KERNEL=bzk` for the dev server (same patch), then
  `E2E_PORT=5174 npx playwright test -c playwright.lab.config.ts --project=chromium`. 554 tests: 542 passed, 2 skipped, 10 failed; run singly 7 of the 10 pass and
  the other 3 fail with OCCT in the same way (results.md).
  Do not copy files into the checkout while it runs, the app reloads in the middle of tests.
- Display meshes: strips for ruled faces (`tess::ruled_strip`), 40 % of the triangles on a rounded block.
- All OCCT baselines are judged with the repaired checks (n4 runs).
- Next: warm WebAssembly over the corpus, clean timings; then import refusals of shells that do not close,
  drafts and concave blends, wrong results 2710 and dev2 3955 (12 holes), dev3 578 and 1244 (mesh).
- Moving, drafting and removing faces works on any solid (`gedit.rs`, `gextend.rs`): 424 of the 429 cases native OCCT
  solves on dev and dev2, 181 of its 220 failures; holdout 161 of 164 and 71 of 103. 16x to 18x geo. mean.
  Cases: `node src/gen-corpus.ts --edits` (also with BENCH_SET=dev2 or holdout). Numbers in results.md.
- Overlay boolean for parts that touch (`gbool/overlay.rs`), random part histories in `bench/tools/fuzz/grid_fuzz.py`.
- Holdout, older categories (build o39): 95 % of what OCCT solves, 57 wrong of 1341, 15.7x geo. mean.
- Blends of concave edges (`gfillet::blend_inner`, on the complement): 174 of 176 cases OCCT solves on dev and dev2,
  82 of 82 on the holdout. Cases: `node src/gen-corpus.ts --inner`. 3x to 5x only.
- The stored OCCT baselines were older than some fillet, chamfer and shell cases. Being run again on all three sets;
  use the new ones.
- Dev against the new native baseline (table at the end of results.md): ALL | 2013 | 1648/1670 (99%) | 207/343 (60%) | 61 | 97 | 14.3x (1647).
- dev2: 1495 of 1527 (98 %), 140 of 282, 79 wrong, 13.2x. Holdout: 1355 of 1421 (95 %), 138 of 279, 63 wrong of 1700, 12.9x.
- Next: speed of concave blends, drafts and splits; blends that end on slanted or
  curved faces (3331, 0602, 1225), then warm WebAssembly and clean timings on an idle machine.

### 2026-12-22, night
| native, against native OCCT 7.6 | dev: solved of OCCT's | of OCCT's failures | dev2: solved of OCCT's | of OCCT's failures |
|---|---|---|---|---|
| boolean | 576/576 | 44/58 | 536/540 | 29/48 |
| split | 194/194 | 8/20 | 181/185 | 1/13 |
| 12 holes | 101/103 | 3/4 | 91/92 | 4/7 |
| extrude, revolve, loft, sweep, draft, transform, rebuild, offset, remove | 29 of 29 cases pass | | | |

- Merged today: STEP import of files with threads and edges off their faces (209 of 211 models), solids from sketches
  (`gcreate`: revolve by any angle and pitch, sweep, loft, taper), shell and blend work.
- Splits use no display mesh any more (9 to 11x OCCT), ruled pairs skip samples outside the face.
- Counted wrong: mostly volumes against OCCT's own inaccurate import of unclean files, and thin wedges in the
  checker's mesh; see "The last cases OCCT solves and we do not" in results.md. No reference or check was changed.
- In work: shells whose inner walls meet (branch wt/shell3).
- `gfillet::chamfer` (two legs) and `gfillet::blend_linear` are not wired to the runner or the adapter.

## Local work — E1v, R1ak, R1al, R1am, R1an

Next check merged face pulls, shell openings and asymmetric chamfers after multi-body STEP import. Profile repeated hide/undo drawing reuse separately from the first hide. Web offer: general coincident surfaces and occurrence-specific STEP labels.
On this Mac set DYLD_LIBRARY_PATH to the absolute kernel/target/validation/occ/lib
directory in the Node process and verify tightvol produces a number first.

## 2026-12-14 local validation
- Retained kernel 2bf503c, Bezier d87ef671. File input now uses bytes. Discarded spline search trial. Seven development STEP inputs block 58 of 160 missing OCCT WASM passes. See results.md for the groups.
- Target is a general kernel usable independently of Bezier. No OCCT fallback counts. Validate through a second host as well as Bezier. The current benchmark and adapter coverage do not establish complete OCCT parity.
- The finite cylinder grid reduces abc 3047 cut-shifted-copy from 1178 to 719 ms in Bezier, still slower than OCCT WASM at 230 ms. Development 1262/301/4, holdout 1019/309/13. Native bzk total factors vs OCCT WASM 10.9x and 4.7x. All 17 remaining wrong results were already wrong at db4f98b. Two former wrong results now pass and 23 refuse.
- At Bezier 5950ce5a, GeometryKernel has 65 required methods. Missing importIges, meshPacket and adoptMeshes. splitForMeshing, importKept, importNames and importColours return null. The other 58 entries include limited support. This list measures the adapter only, not OCCT parity.
- Matching ellipse rims use strips. Bezier 5950ce5a validates both display regressions. 1971 tests and 43 WebKit scenarios per mode passed. Case outcomes unchanged vs 67eccb7. See results.md for the 348 missing OCCT WASM passes.
- Ellipse chords now follow both tangent and deflection limits in the eccentric rim test. Development unchanged, holdout 1019/309/13 passed/refused/wrong.
- The torus mesh keeps interior diagonals off planar caps. UV chord checks on toroidal trims also remove all 22 fine ftc 11 display crossings. All 2908 case statuses unchanged. OCCT still reports a mesh failure.
- Bezier 213645ca supports unequal setbacks on one straight convex edge. All 43 WebKit scenarios passed together in both modes. pnpm check 1969 passed.
- At 143a4d6, development 1262/301/4 and holdout 1018/310/13 (passed/refused/wrong). No new wrong results vs db4f98b. Total factors vs OCCT WASM 11.3x and 5.1x. Category tables and lost passes in results.md.
- The three mesh volume mismatches remain open. Localized differences to cone trims, spherical and cylindrical faces. Reprojecting five edges in OCCT brings abc 1486 within tolerance. The original reference remains in force. The fourth development mismatch is a boolean mesh self-intersection.
- Bezier still lacks IGES import and distributed meshing in pure bzk. Null responses for stored file metadata and mesh splitting do not count as coverage. Several modelling calls cover restricted profiles or topology. OCCT parity is open.
- Bezier b8bd4308 sews closed convex STL input. Pure WebKit modelling 33/33. Hybrid 32/33 then timed-out sketch passed separately.
- Bezier 87254d6c turns axial profiles into cones and frusta. 0a7918d8 turns circular profiles into spheres and tori. All five primitive controls and exploded view pass in bzk and hybrid. STEP regressions unchanged.
- Bezier 2d5eb327 tilts convex planar walls at picked edges or corners and twists one quadrilateral. All 17 move tests pass in pure and hybrid WebKit.
- Reuse the split input mesh for negligible drift. Identical outcomes on 2908 cases. Split total 9.0x development and 9.7x holdout.
- Bezier 3f584f5f uses curve extrema for supported ruled solids. Ellipse and cubic STEP bounds pass.
- STEP elliptical seams stay aligned. Bezier 4b9e059b integrates supported sweep areas and centres. Both regression sets unchanged.
- Check split volume sensitivity. Development 1262/301/4. Both suites have zero wrong splits, with a slowdown from computing parent volume on spline input.
- Natural spline boundaries fixed one development mesh result. Development 1262/300/5, holdout unchanged. The remaining oblique split is sensitive to the reference point.
- STEP import checks sampled winding boundaries before sewing. Detached cylinder regression passes. No status change vs e43a38f. Native bzk vs OCCT WASM 11.8x total development, 5.4x holdout.
- Per-shell split checks active. Development 1261/300/6 and holdout 1018/310/13. One development split and zero holdout splits wrong. Three new refusals, no lost passes since 5ea80a7.
- Full comparison complete for 5ea80a7 vs OCCT WASM. Development 18.7x paired, 11.6x total. Holdout 17.1x paired, 5.4x total. No new wrong results vs db4f98b. Remaining development failures are four mesh, two split and one boolean. See results.md for category totals.
- Aligned circular rims survive STEP import. Development 1261/299/7, holdout 1018/308/15. Bezier 99492c01. Five pure WebKit failures still open (local moves and exploded view).
- STEP shell closure guard enabled. Development 1260/299/8 and holdout 1018/308/15 (pass/refused/wrong). Seven and thirteen former passes respectively now refuse vs pre-guard development and db4f98b holdout.
- Linear sweep volume uses the trim integral for affine trims and supported curves. Bezier 5d0d89c0 passes both profile regressions. Full development run in progress.
- Bezier ef1b7e38 supports rectangular tools wrapped on a cylinder. Both depth signs checked through STEP.

## Owner goals, 2026-12-13
- Cover all OCCT functionality, including operations outside Bezier's current API.
- Match or exceed OCCT reliability in each category. Report wrong answers and refusals separately.
- Aim for at least 10x OCCT per category and 20x over all cases. Measure paired and total times.
  OCCT comparisons alone cannot establish relative speed against Parasolid.

## 2026-12-13 local bridge
- Baseline db4f98b, constructed: 56/69 pass, 13 refused, zero wrong. Native bzk vs occt-wasm 5.25.1: 25.9x total, 27.0x geometric mean (50 timed pairs). Not comparable to native OCCT.
- CAD: planar face sweeps, including holes. Push and merged box pull tested against OCCT. Seamed joins and detached pulls fall back for naming. Plane split, reflection, scaling and STL now wired. Revolve accepts axial rectangles. Ellipse and cubic sweeps tested through STEP. Measurements and contact cover basic analytic cases. Face ancestry now passes the separate plug regressions. WebKit round measurement fixed. Shell now refuses inverted circular rims. NIST failures and holdout remain open. Full circular rims supported individually. Support point and line contact with straight solids and resting cylinders. Penetrating corner cuts still fall back. Convex planar face editing and removal of through bores tested. Constructed 61 of 69, 8 refused, zero wrong. Direct drill in planar profiles. Fixed stale Thickness rollback in Bezier. Bezier meshes selected solids in parent face order and checks nearby analytic solids. Radius edits cover full cylindrical walls in straight extrusions. Two coaxial circles loft to a frustum. Straight normal sweeps use extrusion. Flat face outlines and transverse sections available. Circular rim bands, convex drawing views and horizontal sections tested. Whole selection previews preserve handles. Candidate holdout 1031 pass, 281 refused, 29 wrong. Comparison pending.



## 2026-12-12 (latest)
- r86: contact in a common plane is ON by default (BZK_NO_COPLANAR to switch off; DESIGN.md
  "Contact in a common plane"). New dev cases boss-on-face / pocket-in-face (196, gen-corpus.ts
  --contact): bzk 162 pass, 0 wrong (was 1/196), OCCT native 190, 13.5x where both solve.
  Regression r86 vs r78 on boolean/split/cut12/fillet/chamfer/shell: no status change; fuzz 0 wrong.
  Holdout h86 (r86, 1341 cases incl. 178 new contact cases; aggregates only, node src/goal.ts
  h86.jsonl against occt-native-holdout + contact baseline): keep 994/1173 (85 %), beyond 37/168,
  30 wrong (boolean 8, split 5, step 5, mesh 5, cut12 3, import 2, shell 2), 21.2x both, 5.8x total;
  boolean keep 85 %, 13.2x both, 3.8x total.
- Native OCCT boolean baseline was wrong (runner swapped x and z of translate, fixed
  d8297a4); reruns merged into results/occt-native-{abc,nist,holdout}.jsonl: OCCT passes
  360/419 dev booleans (not 50).
- Dev goal table r78 (node src/goal.ts r78-all.jsonl on2.jsonl): keep 985/1103 (89 %), beyond
  112/276 (41 %), 12 wrong (boolean 1, mesh 6, split 4, step 1), 9.9x total, 20.4x where both
  solve; boolean 89 % keep, 62 % beyond, 7.7x total, 15.8x both.
- r80 (d080d0b): rebuilt faces on periodic surfaces chain parameter curves by whole periods
  (BZK_NO_PERIOD_CHAIN): ftc_11 fuse/cut/intersect-turned on the exact path (23 vs 46 ms),
  intersect no longer wrong (bzk cut+intersect = input volume to 1e-10, OCCT off by 1.8e-4).
  Regression r80 (boolean, split, cut12, fillet, chamfer, shell) queued after holdout h78.
- Remaining dev wrong results are on dirty STEP files (OCCT's projected parameter curves far
  off the edges; results.md): tessellate 1486, 2464, 3331, 4058, 4211, ftc_07; split 2710 x2,
  4106, 4211; step 4058.
- Dev OCCT baseline file $S/on2.jsonl = the earlier merge (fresh mesh times, fixed fillet and
  chamfer cases, constructed) with the 1/8-deflection re-checks; results/occt-native-{abc,nist}
  and occt-wasm-{abc,nist}.jsonl now also carry the fresh mesh times (the files are gitignored:
  local only; the logs are committed).
- Holdout h74 (r74 build, aggregates only, against the fixed baseline): keep 854/991 (86 %),
  beyond 36/172 (21 %), 37 wrong (boolean 14, split 5, step 5, mesh 5, cut12 4, import 2,
  shell 2), total 6.1x, 22.8x where both solve; boolean 91 % keep, 4.0x total, 12.9x both.
- Opt-in since r74: BZK_RESEAM (closed B-spline surfaces re-seamed on import; 2293, see
  results.md), BZK_SHALLOW (no gain), BZK_BRANCH_LOW (two-way trace below sin 0.15,
  strict; r77 regression running), default-on BZK_NO_REFINE_CROSS (coarse boundary
  crossings confirmed at 256 samples per edge; 4106 fuse passes; in r77).
- Dev goal table (r69 bzk against the fixed baseline; node src/goal.ts cur.jsonl on2.jsonl):
  boolean keep 88 %, beyond 55 %, 7 wrong, 7.2x total; split 95 %/25 %, 4 wrong, 5.8x;
  cut12 91 %, 11.1x; import 94 %, 23.5x; step 93 %, 33.7x; mesh 89 %, 6 wrong, 25.2x;
  fillet 73 %, 18.3x; chamfer 74 %, 23.1x; shell 66 %, 45.6x. All: keep 89 %, beyond
  35 %, 18 wrong, 9.6x total, 19.5x where both solve.
- New: equal cylinders on crossing axes with free crossing vertices (BZK_NO_CROSSING),
  primitives (planar, cylinder, sphere) through the general boolean (BZK_NO_PRIM_G),
  reflex blend ends opt-in (BZK_REFLEX), fuzzers in bench/tools/fuzz (FUZZ_DIR,
  FUZZ_EQUAL=1 adds equal-pipe cases to bool_fuzz).
Next: boolean keep (45 cases OCCT solves): branch points and corners on the mesh path
(spline faces: exact spline sections), STEP import gaps (2326, 307, 746), self-crossing
rebuilt faces (2710, 3331, 4058, 4106).

## Current plan: see PLAN.md (2026-12-11)
Order: phase 1 open-ended designs (exact boolean without the auxiliary mesh, fillet as shape
operation, shell as offset plus boolean, incremental history rebuild, tolerant import), phase 2
missing features, phase 3 reliability, phase 4 speed.

Latest measured (2026-12-11, native, totals over the category vs native OCCT 7.6):
- r51 (gxsect: two-at-one along arc length, implicit separation of face pairs): boolean 2.84x,
  split 4.86x, cut12 9.86x; no pass lost against r50, ftc_06 split-oblique unsup -> pass.
- r53 (+ finer branch samples on small radii, Newton polish of ruling samples, ruled surface
  frame moved to the face, lines based next to the faces, pcurve deviation check): boolean 3.06x,
  split 4.87x, cut12 9.59x; no status change against r51.
- Fillet/chamfer (gfillet: curved side edges, curved end faces, 7a11f83): fillet 16.6x, 39/56 of
  OCCT's passes; chamfer 18.6x, 33/46; zero wrong.
- r55/r57 (exact parameter curves: lines and the new PCurve::Trig for conics, geom.rs
  pcurve_exact; wrap check in faces_from_uses): no status change in any category against r53.
  Totals over native OCCT: boolean 3.22x, split 4.85x, cut12 10.2x, import 21.9x, step 28.4x,
  mesh 21.0x, fillet 17.1x, chamfer 19.6x, shell 36.8x.
- Holdout h53 (r53 build, aggregates only): keep 85 %, beyond 59 %, 50 wrong (22 boolean), 4.9x
  total. Wrong results on unseen models are the main open problem (results.md r54-r56).
- gmass.rs (new): volume from boundary integrals (divergence + Green, closed-form inner integral
  for plane/cylinder/cone/sphere/torus), matches OCCT's tight volume to 1e-12..1e-15 on most
  models, 0.07-0.8 ms per model. BZK_PRINT_VOL=1 prints it in bzk-run. The boolean's shell signs come from it
  (on; BZK_NO_EXACT_SIGN=1 off) when every face is analytic and no shell is a void. r58 against
  r57: no status change; boolean 3.33x, split 5.00x, cut12 9.86x (noise).
- Switches: BZK_FREEFORM (opt-in), BZK_WIRE_CHECK (opt-in, false positives), BZK_SLIVER (opt-in),
  BZK_EXACT_BREAKS (opt-in, 4106), BZK_FOLD (opt-in), BZK_SPLIT_VOL (opt-in), BZK_BRANCH_N;
  on by default with BZK_NO_* to turn off: TOUCH_FAR, TWO_AT_LEN, SEP, SMALL_R, POLISH, RECENTER,
  REBASE, PC_CHECK, EXACT_PC, WRAP, EXACT_SIGN.
- r63 (2026-12-12; 2D wire closure check, nearest-point ellipse parameter, 2x edge tolerance
  for off-curve end crossings, certified torus pair exclusion, closed-branch hint unwrapping,
  near-end sample dropping, exact-path mean-tangent cut): boolean 5.07x, split 5.61x, cut12
  11.0x over native OCCT; against r61: six unsup/FAIL -> pass (1002 x3, 2820 x3), no new wrong.
  Exact path handles 292 of 419 boolean programs (census63; was 250 at r47). The rest: 51 a
  face that is not analytic, 24 STEP import refusals (imprecise files: vertices off curve ends
  by 1e-3, offset surfaces, poles), 13 rebuilt-face checks after the section, ~20 single
  degenerate contacts.
- Split volume with tight integration (user agreed 2026-12-12): tried, reverted (OCCT's tight
  integration is itself unstable on those spline models; 3 pass -> FAIL for every driver).
- Switches now also: BZK_NO_CLOSED2D, BZK_NO_ELL_NEAR, BZK_NO_TIGHT_OFF, BZK_NO_TORUS_CLEAR,
  BZK_NO_ZERO_SEG, BZK_NO_NEAR_END, BZK_NO_MID_TANGENT (on by default); BZK_SHALLOW (opt-in).
Next concrete steps: holdout rerun with r63 (aggregates only); tolerant STEP import (vertex
tolerances from the files' gaps, pcurve ends snapped) for 785, 2326, 3475; coincident planes
and tangent contacts along face boundaries (3047); spline-spline sections (1356, 3948, ftc_10);
fillets that run past a side edge (13 fillet/chamfer cases OCCT solves).

## Works
- `corpus/fetch.py --write-manifest` (or without flag to verify): NIST (11) + ABC sample (100), manifest committed.
- `corpus/constructed.ts`: 69 hand-built cases with analytic answers.
- `bench/`: `npm install`, then `node src/run.ts --driver occt-wasm|occt-native [--source constructed] [--filter re]`.
  Native runner: `bench/occt-native/build.sh` (needs Ubuntu libocct-*-dev 7.6).
- `node src/gen-corpus.ts` writes `bench/cases/corpus.json` (~30 s per model, ray-cast references).

## Baseline (constructed cases)
- occt-wasm 5.25.1: 62/67 pass (2 unsupported: per-face offset).
- occt-native 7.6.3: 64/69 pass.

## Kernel (kernel/, Rust crate bzk)
- `cargo build --release` → `target/release/bzk-run` (same text protocol as the native OCCT runner).
- Bench: `node src/run.ts --driver lab-native --source constructed`, then
  `node src/report.ts results/lab-native.jsonl results/occt-native.jsonl results/occt-wasm.jsonl`.
- WASM: `RUSTFLAGS="-C target-feature=+simd128" cargo build --release --target wasm32-wasip1 --bin bzk-run`,
  driver `lab-wasm` (runs the .wasm in Node through bench/src/drivers/wasi-run.mjs).
- One case's program as text: `node bench/src/dump.ts boolean/box-union-generic 2000 | kernel/target/release/bzk-run x /dev/null`
  (for profiling: callgrind with `CARGO_PROFILE_RELEASE_DEBUG=true`).
- Modules: poly.rs (planar face lists, prototype 1), geom2.rs (2D regions with exact arcs,
  booleans), prism.rs (slab stacks: booleans, split, transforms, faces), cbrep.rs (B-rep with
  planes/cylinders, assembly, BREP text), brep.rs (planar B-rep). Runner picks prism path when
  axes are parallel, else planar path, else "unsupported".
- lathe.rs: solids of revolution (region in (r, h)); faces with given parameter lines.
- 52/69 constructed cases pass, 0 fail. Best: 14.4x over occt-wasm (wasm vs wasm, 46 cases),
  40.2x native vs native. Timing includes B-rep assembly. Fillet/chamfer/shell/offset/remove are
  2D edits of prism regions or revolution profiles (bzk-run.rs: corner_op, face_op).
- Target (results.md, "What is published about Parasolid"): no public Parasolid timings exist;
  aim for >=10x over OCCT at equal or better reliability in every category.

## General B-rep (gbrep.rs, stepin.rs, stepout.rs, tess.rs)
- Steps `import`, `stepRoundtrip`, `tessellate` on STEP files work natively in bzk-run (shape kind G).
- Check all corpus imports: `cd bench && BZK_BREPCHECK=<native brepcheck tool> node src/try-import.ts [re]`
  (`BZK_RUNNER=` selects another bzk-run build). 97/111 valid, 2 volume differences that are OCCT's
  inaccurate references (results.md), 12 unsupported.
- Native OCCT diagnostics: small C++ tools built against /usr/include/opencascade (7.6):
  BRepCheck status per subshape, per-face area/volume, edge curve-vs-surface deviation (not in repo;
  build line `g++ -O1 -std=c++17 x.cpp -I/usr/include/opencascade -lTKBRep -lTKTopAlgo -lTKG3d -lTKG2d -lTKMath -lTKernel -lTKGeomBase -lTKSTEP -lTKXSBase -lTKGeomAlgo -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209`).
- Booleans on G shapes (gbool.rs; DESIGN.md "Booleans on general B-reps"): fuse/cut/common,
  split (half-space box), cutMany (merged disjoint tools); rigid transforms. Refuses with
  "unsupported" when exact and mesh topology could differ (retries at 4x, 16x finer meshes).
  Corpus boolean category: ~330 of 438 pass (results.md 2026-12-10); remaining fails are cases
  OCCT also gets wrong. Debug: BZK_DEBUG=1 (events, refusals), BZK_DEBUG2=1 (result face wires).
- OCCT diagnostics now in bench/tools (build.sh): brepcheck, badface, shells, shellcontact.
- Fillet/chamfer/shell on G shapes: not yet (go to OCCT).

## Corpus status (2026-12-10, build after 472b64e, native, 1302 cases)
| category | n | bzk alone | OCCT 7.6 native | occt-wasm | speedup vs OCCT native (n) | vs occt-wasm (n) |
|---|---|---|---|---|---|---|
| boolean | 419 | 324 | 50 | 364 | 2.6x (41) | 3.9x (307) |
| cut12 | 105 | 87 | 100 | 100 | 2.2x (87) | 2.3x (87) |
| split | 210 | 180 | 190 | 190 | 8.4x (178) | 9.7x (178) |
| import | 111 | 101 | 105 | 105 | 23.2x (99) | 21.7x (99) |
| step | 105 | 98 | 104 | 105 | 30.0x (97) | 25.5x (98) |
| mesh | 105 | 93 | 105 | 105 | 2.1x (93) | 2.2x (93) |
| fillet | 71 | 30 | 49 | 49 | 51.7x (30) | 64.6x (30) |
| chamfer | 71 | 30 | 43 | 43 | 45.8x (30) | 69.1x (30) |
| shell | 105 | 20 | 29 | 29 | 47.9x (19) | 63.7x (19) |
| ALL | 1302 | 963 | 775 | 1090 | | |
- mesh row: tight-integration volume check (results.md 2026-12-11), all three drivers re-run.
- boolean, cut12, split rows: re-run after the unlimited cylinder aspect (results.md).
- 1302 cases: the blend fix (results.md) dropped 8 fillet/chamfer cases of models with no convex
  edge left. bzk wrong where occt-wasm is right: 31 (25 mesh, mostly the 1e-9 reference-volume
  question; 3 boolean, 1 cut12, 1 split, 1 step).
- Run with `BZK_RUNNER=<binary> node src/run.ts --driver lab-native --source abc|nist`, then
  `node src/report.ts lab.jsonl occt-native.jsonl occt-wasm.jsonl`.

## Goal (owner, 2026-12-11), per category, measured by `bench/src/goal.ts`
- at least 20x faster than native OCCT, counted over all cases (geometric mean over the cases both
  solve, and total time over every case both ran);
- every case OCCT solves, bzk solves too, plus at least half of the cases OCCT fails;
- zero wrong results: refuse instead;
- all of this also on models never looked at during development: the holdout set
  (`python3 corpus/fetch.py --holdout`, `BENCH_SET=holdout node src/gen-corpus.ts`, run with
  `BENCH_SET=holdout node src/run.ts ...`). Only aggregate numbers of the holdout set are read;
  no holdout case is ever debugged.
Only then is bzk likely ahead of Parasolid; a real comparison (e.g. through Solid Edge Community
Edition, which runs on Parasolid) would be needed to know.

First goal report (2026-12-11, bzk best of full4 + boolean re-run + tight mesh run, vs native OCCT):
| category | keep | beyond | wrong | refused | speed both solve | speed total |
|---|---|---|---|---|---|---|
| boolean | 41/50 | 298/388 | 10 | 89 | 2.6x | 1.1x |
| chamfer | 30/46 | 0/32 | 0 | 48 | 45.8x | 28.5x |
| cut12 | 87/100 | 2/7 | 2 | 16 | 2.2x | 2.1x |
| fillet | 30/56 | 0/27 | 0 | 53 | 51.7x | 35.7x |
| import | 99/105 | 2/6 | 0 | 10 | 23.2x | 7.5x |
| mesh | 92/103 | 1/2 | 6 | 6 | 1.4x | 1.2x |
| shell | 0/29 | 0/76 | 0 | 105 | – | – |
| split | 178/190 | 6/24 | 5 | 25 | 8.4x | 2.0x |
| step | 97/104 | 1/1 | 1 | 6 | 30.0x | 11.4x |
| ALL | 654/783 | 310/563 | 24 | 358 | 8.4x | 1.8x |

## Exact section (kernel/src/gxsect.rs, 2026-12-11)
- Booleans first try the section without any mesh (DESIGN.md "Exact section before the mesh");
  the mesh path runs when it refuses. Covers 387 + ~10 of the 734 boolean/cut12/split programs
  (exact-only statistics: `BZK_DEBUG=1 BZK_EXACT_ONLY=1 bzk-run ... < prog`).
- Regression r9 against yesterday's boolean baseline (boolean 438, cut12 107, split 214):
  343/93/183 pass, 7/2/5 fail (all failing before too), 88/12/26 refused; vs yesterday +12
  pass, 3 wrong now refused, 4 correct now refused (3331 cut/intersect-turned, 4346 cut-12:
  near-vertex crossing of a two-edge boundary; 1622 split-mid-z). Geometric mean 1.07x over
  yesterday (1.39x over the first exact build): the exact path is not yet clearly faster than
  the coarse mesh path where that works.
- Speed so far: face domains coarse first (2e-4 x size, fine 1e-6 only near a boundary), box
  runs of 32 segments for boundary tests, edge-root sampling refined only where the distance
  bound allows a root, only the other solid meshed for point classification.
- Env: BZK_NOEXACT (mesh path only), BZK_EXACT_ONLY, BZK_TIME (also counts pairs and root
  searches), BZK_DEBUG_X (arc offsets), BZK_NOBRANCH2.
- Holdout: OCCT native baseline done (bench/results/occt-native-holdout.log, 732 of 1163 pass).
  First bzk run (bench/results/lab-native-holdout.log, before the shell-pick and tight-volume
  fixes): keep 616/732 (84 %), beyond 233/431 (54 %), 11.3x where both solve, 3.9x total, 70
  counted wrong (25 shell "ambiguous pick" = broken cases, fixed since; boolean 17, split 8,
  mesh 7, step 6, cut12 4, import 3). Shell, split and step to be re-run for all drivers.

## Goal now: a standalone kernel (no OCCT fallback)
The owner's direction (2026-12-10): bzk must stand on its own, with every feature OCCT offers and
more. OCCT stays only as the measure and, until then, as the hybrid fallback. A category drops
the fallback when bzk alone is at least as reliable as occt-wasm on it (the stronger baseline).
Gap per category (bzk alone vs occt-wasm, 2ddae34): boolean -46 (318 vs 364), cut12 -18,
split -77, import -5, step -8, mesh -30 (24 of them the reference-volume question),
fillet/chamfer/shell -106 (not implemented on general B-reps).
Order of work:
1. Booleans/split/cut12 without refusals: the unsupported reasons (corners, traces not reaching
   their end, tangent and coincident contact) need exact handling, not refusal. Coincident
   planar faces and tangent cylinder-plane contact first (most frequent in split and cut12).
   Analytic intersection curves for elementary pairs (plane/plane, plane/cylinder, plane/cone,
   plane/sphere, coaxial) remove tracing there entirely.
2. Import/step/mesh: trace the remaining 13 import/step differences one by one.
3. Fillet and chamfer on general B-reps (rolling ball between two faces, then chains and
   vertex blends), shell/offset, draft, face removal and moving (Kernel: removeFaces etc.).
4. Remaining Kernel calls (loft, sweep, wrapTool, sectionDrawing, IGES, mesh import, STL).
5. Speed: labelled-mesh cost (see below), threads, WASM corpus run.

## Exact plane split (kernel/src/gsplit.rs)
- `bzk::gsplit::split_plane(g, o, n)` -> (below, above); used first by bzk-run's split
  (`BZK_NO_GSPLIT=1` disables, `BZK_DEBUG_SPLIT=1` prints its refusal). Split category: 183/214
  pass (OCCT native 190/210), 7.0x faster than OCCT native. See results.md 2026-12-10.
- Shared from gbool.rs: `faces_from_uses` (wires from edge uses, angle rule at touching
  vertices) and `assemble` (shells, solids, voids).

## Exact fillet and chamfer (kernel/src/gfillet.rs)
- `bzk::gfillet::blend(g, edges, size, fillet)`: straight convex edges between two planes, ends
  meeting exactly three edges, straight side edges, planar end faces (circle, ellipse or line
  cut). Removed parts of faces must hold no other edge and must not overlap, else refused.
  bzk-run maps picks to the nearest edge. `BZK_DEBUG_BLEND=1` prints edges and ends.
- Refused today: 26 side edges that are arcs (the edge runs into a rounded corner tangentially:
  a real fillet continues along the tangent chain; OCCT fails 18 of these 26 against the
  single-edge reference), 6 blends past a side edge, 5 ends with more than three edges.

## Exact shell (kernel/src/gshell.rs)
- `bzk::gshell::shell(g, open_faces, t)`, `pick_faces(g, points)` (distance between shapes,
  ties ambiguous as in the OCCT driver). Planes, cylinders, cones, spheres, tori move inward;
  vertices solved on the moved faces (damped Gauss-Newton, isolation check), edges refitted as
  lines or coaxial circles; concave lines get a rolling-ball cylinder, closed concave circles a
  torus ring, three concave lines between planes a corner ball, like OCCT's default (arc) join.
  Topology changes are refused. `BZK_DEBUG_SHELL=1` prints refusal details.
- Shell 20/105 (OCCT 29/105), no wrong result, 47.9x over OCCT native.
- Refused: 31 ambiguous picks (OCCT the same), 20 vertices where two concave edges meet with
  a convex one (cylinders crossing: needs cylinder-cylinder cuts), 9 B-spline or other faces,
  8 faces that vanish (OCCT fails all 8).
- Risk: no global check that the inner offset stays clear of distant faces (a slot narrower
  than 2t whose walls are not neighbours); the benchmark's self-intersection check covers the
  corpus, the kernel itself does not yet.

## 2026-12-11 afternoon: r12/r13
- Mesh x mesh candidates now come from a bounding-volume tree (kernel/src/bvh.rs): coarse
  levels with long triangles were quadratic in the old uniform grid (3047: 220 ms -> 17 ms).
- r12 regression vs r11 (boolean/cut12/split/mesh, 1e-9-only tight check): no new failure,
  2710 cut12 FAIL -> refused, 3331 cut12 FAIL -> pass, 1.07x geometric mean.
- r13 (commit 8ae5ef9): contour section for analytic pairs that have no closed form and are
  not ruled-vs-quadric (torus pairs: 121 of the 347 programs the exact section refuses are
  blocked only by those). `contour_ssi` in gxsect.rs: quadtree on one face's parameters, cells
  dropped by |f(centre)| > speed bound x half-size (f the other surface's distance function,
  1-Lipschitz), leaves ~2e-3 x size each checked for one simple arc. OFF by default; on with
  BZK_CONTOUR=1 until a regression run shows no new wrong result. First try: 9 of 40 torus
  programs exact; 163 cut-shifted exact in 18 ms. Also fixed ruled_ssi against planes.
- Total time is dominated by mesh-path outliers (boolean: bzk 23.3 s vs OCCT 33.7 s over 438
  cases; 3047 cut alone 2.3 s vs 19 ms). Import: five parts take 940 of 1437 ms, mostly
  parameter curves on B-spline faces (stepin base_pc -> geom::pcurve -> invert).

## Mesh baseline corrected (2026-12-11, commit ac54031)
- OCCT drivers had timed a stored triangulation from the second repetition on (results.md).
  Re-run with a fresh shape per repetition: OCCT mesh times are 5-7x what was recorded
  (geometric mean factor 0.15 native dev, 0.19 native holdout, 0.17 occt-wasm dev). Logs:
  bench/results/occt-*-mesh-fresh.log. Use $S/on2.jsonl-style merges: old OCCT mesh records
  are wrong.
- Dev goal report with it (bzk r12): mesh 14.0x where both solve, 10.0x total; ALL 10.6x
  where both solve, 2.8x total.
- Splits through the boolean fallback: both halves from one section (gbool::boolean_pair).

## Holdout, bzk r14 (2026-12-11 evening; aggregates only, never debug holdout cases)
- `node src/goal.ts results/lab-native-holdout.jsonl results/occt-native-holdout.jsonl`
  (OCCT holdout baseline: shell re-run with unambiguous picks, mesh re-run fresh).
- 862 pass / 47 fail / 254 refused of 1163. Keep 626/743 (84 %), beyond 236/420 (56 %),
  15.0x where both solve, 4.4x total. Wrong: boolean 16, split 8, mesh 7, step 6, cut12 4,
  import 3, shell 3. Per category total speed: boolean 3.3x, cut12 4.0x, split 3.3x, import
  9.0x, mesh 9.8x, step 12.3x, shell 16.9x, fillet 38.8x, chamfer 40.3x.
- Split regression r14 vs r12 (dev): no status change, 1.10x geometric mean.

## Next
- Holdout run of bzk (`BENCH_SET=holdout BZK_RUNNER=... node src/run.ts --driver lab-native --out
  results/lab-native-holdout.jsonl`), then `node src/goal.ts` on it: aggregates only.
- Exact section speed: on 1876 it still costs 27 ms (mesh path 9 ms): 597 face pairs, 2424 edge
  root searches. Ideas: pair culling by tight face boxes (cylinder boxes are grown by r), skip
  pairs whose curves miss both faces' boxes before searching edges; edge pieces and assemble
  take as long as the section on 268.
- Exact section coverage: B-spline faces (82 programs), non-coaxial surfaces of revolution
  (38), rulings crossing an asymptote (21).
- Booleans wrong where occt-wasm is right (4): 3435 intersect (two edges of one solid closer
  than float32, the checker's welded mesh pinches there: a sliver bzk makes and OCCT does
  not), 346 cut-turned (a curved face pokes 2e-3 through a slanted plane: the intersection
  curve or its trim is off), 3331 cut12 (BRepCheck), ftc_11 intersect. Tools: bench/tools/topo
  (edges per face count and direction per solid), bench/tools/facevol (volume per face,
  default and tight integration, two shapes compared).
- Mesh-volume references: OCCT's own default volume of 4058 moves by 4.2e-6 relative with a
  tight integration (1092.9368 -> 1092.9322), so a 1e-9 tolerance against the default value
  does not measure accuracy for such parts (question to the owner still open). More evidence
  (bench/tools/facevol, OCCT 7.6): 123 and 3292 integrate to exactly the same volume for
  OCCT's own import and bzk's (135135.303771, 248780.811486), while the occt-wasm reference
  differs from both by 7e-9 and 2e-9; 1255: default volumes differ by 7.5e-7, tight ones agree
  to 5.5e-11. 25 of the 32 mesh fails are such 1e-9..1e-7 differences. Tighter parameter
  curves (BZK_PCTOL=1e-9) change none of them. Nothing changed in the check.
- Fillet: tangent chains (continue the blend round the rounded corner: cylinder/torus pieces),
  vertex blends where three blended edges meet, curved faces next to the edge.
- Shell: vertices where two concave edges meet a convex one (crossing cylinders); a global
  clearance check of the inner offset; B-spline faces.
- gsplit: general intersection curves (sphere, torus, revolution, B-spline faces crossed
  obliquely): trace h = 0 between the boundary events with the exact walk order.
- STEP import: "wire not closed in parameter space" refuses 35 cases across categories.
- Boolean speed: cylinders and cones are now meshed without an aspect cap (ruled surfaces:
  long triangles along the rulings are exact). 12 holes on 1533: 590 ms -> 26 ms (OCCT 19 ms).
  Next: profile the remaining time per stage (mesh, mesh-mesh crossing, tracing, rebuild) on
  the slowest both-pass booleans; exact analytic intersection curves for plane/plane,
  plane/cylinder, plane/cone and coaxial pairs would skip the tracing.
- Wrong boolean repro: abc/00004058/split-mid-z through the boolean fallback at
  rel = 8.173e-4 (instead of 1e-3) returns a section face with wrong trim (bad mesh edges at
  z = 0.5, faces 19/20). Default refuses it (degenerate contact): the bug is latent.
- STEP import poles: see results.md (2026-12-10, not kept); bzk's own mesher needs to handle a
  degenerate edge on a B-spline face first.

## 2026-12-11 evening: r16

- Binary of record: kernel at ad0b4a8 (`cargo build --release`), dev results r16 (1371 cases):
  1035 pass, 18 fail, 318 refused; no status change against r14.
- Checker: open meshes are confirmed with `bench/tools/meshretry` (build with
  `bench/tools/build.sh`); 590 split-oblique now passes (it was an OCCT BRepMesh defect).
- Import: Newton inversion at domain bounds fixed, pcurve derivatives cached; import total
  818 ms vs OCCT native 7050 ms (8.6x, was 4.9x).
- Remaining dev wrong results where OCCT is right: the six tessellate tight-volume cases and
  4058 step-roundtrip, all dirty STEP files (edge curves 7e-4 .. 1.1e-2 off their faces in
  OCCT's own reading); see results.md. Everything else wrong is also wrong for OCCT.
- Next: boolean total time (18.8 s vs OCCT 33.7 s, 1.8x). Four cut-shifted-copy cases take
  1.1-1.7 s each on the mesh path (coincident faces refused by the exact section).

## 2026-12-11 late: r22 (commit after ff0ef6b)
- Binary of record: kernel at the latest commit; dev results r22 for boolean/cut12/split, no status change against
  r19/r20 (boolean 343 pass 7 fail, cut12 93/0, split 184/4).
- Totals vs native OCCT (dev, same case set as top.js): boolean 2.05x (16.4 s vs 33.7 s), cut12 6.87x, split 4.21x.
- New since r16: exact plane split on B-spline faces (control-net monotone graphs, gsplit.rs), ruled section by
  trigonometric coefficients (gxsect.rs ruled_ssi), parallel equal-angle cones as the linear case, precise touching
  test by golden section on the discriminant, boundary pieces classified at several points.
- Where boolean time goes (r22, passing cases): exact path 427 cases 4.6 s (about 4x faster than OCCT there);
  refused by the exact section and done on the mesh path about 170 cases 16 s. Refusal reasons by time: non-analytic
  faces 4.6 s (42), non-coaxial surfaces of revolution 1.7 s (29), 3047 tangent plane/cylinder 1.6 s, rulings
  crossing an asymptote 1.3 s (31), 1441 pieces along a face boundary 1.2 s, crossings off the curves 1.1 s (14).
- Tools (scratch, recreate if lost): per-program first refusal with
  `BZK_EXACT_ONLY=1 BZK_DEBUG=1 bzk-run ../corpus out.brep < prog.in | grep -m1 "^exact section:"`;
  pair census with BZK_CENSUS=1.
- Next: exact section for B-spline faces against analytic faces (needs edge/curve crossings against a parametric
  surface and a pair-level, not solid-level, refusal), then non-coaxial surfaces of revolution.

## 2026-12-11 night: r25
- NURBS surfaces and curves evaluate by per-span polynomials (geom.rs PatchCache / SpanCache; BZK_NO_PATCH=1 for the
  old way). Full dev run r24: no status change against r16. Totals vs native OCCT (goal.ts, dev):
  import 16.0x, step 22.6x (goal speed met), mesh 13.4x, fillet 26.9x, chamfer 23.1x, shell 32.7x, split 4.5x,
  cut12 7.5x, boolean 2.2x; all categories 4.1x.
- Speed goal still missed: boolean, cut12, split, import, mesh. Coverage goal missed everywhere (fillet/chamfer/shell
  keep only 61-67 % of OCCT's solved cases).
- Next: boolean exact path itself (median 2.6 ms vs OCCT 7.4 ms: section 48 %, boundary checks 22 %, volume-sign mesh
  21 %); torus pairs (23 programs need torus/torus); B-spline faces in the exact section.

## 2026-12-11 night: r28-r32 (latest commit e8801f0)
- Goal table on r31 full dev run (all 1371 cases, no status change against r24): speed total
  vs native OCCT: mesh 20.4x (dedicated run r29: 21.0x), import 19.6x (dedicated r31: 21.1x),
  step 25.8x, fillet 30.3x, chamfer 26.1x, shell 34.4x, split 4.6x, cut12 7.4x, boolean 2.2x.
  Speed goal met: mesh, import (thin margin, timing noise ~5 %), step, fillet, chamfer, shell.
- What made mesh and import fast: tess.rs refinement tests only triangles at new points and
  inserts in Hilbert order; display meshes of cylinders/cones stretch the grid along the axis;
  NurbsS::at without derivatives; STEP parser interns names; pcurve fit test by one
  Gauss-Newton step (Surface::fit_at).
- Boolean time is the mesh path: 154 programs 13.4 s of 17 s (exact path 181 programs 1.1 s).
  Refusal reasons of the exact section weighted by mesh time: non-analytic faces 2.8 s,
  non-coaxial revolution pairs 1.8 s, plane tangent to a cylinder (3047) 1.4 s, rulings across
  an asymptote 1.3 s, face boundary misses a vertex 1.2 s, crossing off the curves 1.0 s,
  piece near a face boundary (1441) 0.9 s. Mesh-path first-level failures: results.md r32.
- Next: (1) more programs on the exact path, largest time first; (2) mesh-path first level
  succeeding more often (tessellation "boundary crosses itself in parameter space" at coarse
  level: refine the boundary sampling locally instead of failing); (3) the exact path itself
  (890: section 16 ms for 18 arcs before r32).
- Six mesh wrong results: import volume vs OCCT's projection on files whose edges lie up to
  3e-4 off their faces (bench/tools/pcdist); check unchanged.

## 2026-12-11 evening: r35-r41 (boolean speed)
- Kept in the default build (r41): ray grid for point-in-mesh tests; shell signs decided shell
  by shell on meshes of the open shells (coarse first); plane-cylinder tangent pairs skipped
  when the ruling misses a face; event vertex tolerance covers its edges' ends (8 programs from
  the mesh path to the exact path, 1569 400-600 ms -> 22-39 ms); "outside one face" decides
  before the other face's classification; ruled/quadric sections split at rulings parallel to
  an asymptote (11 more exact programs); per-row segment buckets for grid points; a tight
  classification (margin from the face's own tolerances and measured parameter-curve
  deviation) for pieces too near both boundaries.
- Off (env switch, with the reason in the code): CDT frame (BZK_FRAME), spade bulk load
  (BZK_BULK), cheaper sign mesh (BZK_SIGN_COARSE), contour section (BZK_CONTOUR), local
  refinement (BZK_SPOTS), tangent touch (BZK_TOUCH). Frame, bulk load and the cheaper sign
  mesh each let a latent mesh-path bug through (3815, 4106 cut-shifted; 4058 intersect-turned):
  level-1 results whose faces have self-crossing wires near intersection edges of large
  tolerance (up to 3e-3), caught today only by accident (the result's labelled mesh failing).
- r38 numbers (boolean total over native OCCT): 2.56x (r34 2.20x), cut12 8.7x, split 4.5x.
  r41 regression running at the time of writing (see results.md).
- Next: (1) an explicit check for those level-1 results (wire self-crossing of rebuilt faces
  with intersection edges, or a tolerance bound on new edges per level), then frame + bulk
  load (5-20 % of meshing) can go on; (2) more programs on the exact path: two crossings at one
  point (intersection through a face vertex, 1832), crossing off the curves (2185: nearly
  parallel cylinders, a branch narrower in u than the 512 samples), closed branch with a
  missing crossing (1441 cut-shifted), coincident faces (3047 cut-shifted); (3) B-spline faces
  in the exact section (47 programs, the largest refusal by time).
- STEP assemblies written by HOOPS Exchange are read (30 December): the two placements of a transformation may be swapped, a mapped
  item in a drawing view places nothing, a plain representation may list solids, and a part without a body or with open sheets only
  is left out alone. 67 of 67 files refused before open now; bodies stand where OCCT 7.8.1 puts them. 509 kernel tests pass.
  Not run yet: the benches, the adapter's tests, the WebAssembly build. Sheets left out are only said on stderr; the app should say it.
