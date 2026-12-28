# Log

Newest first: date, fault, cause, commit, how it was checked.
Commits are Bezier's `windows/finish-1.6.7` unless another repository is named.

## Machine
Windows 11 Pro 26200 (virtual), 6 cores, 16 GB, GTX 1650 passed through (driver 595.95, no error). By itself Bezier draws
in software here: the screen of the virtual machine hangs on the basic display adapter and WebView2 follows the screen. Started with
`WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=--use-adapter-luid=<high>,<low> --ignore-gpu-blocklist` it draws with the GTX, so both can be measured.
Browser tests run on the card the same way. Work, tools and browsers are on the second disk, the system disk is nearly full. Rust 1.101.0, Visual Studio Build Tools 2022 with SDK
22621, Node 26.13, pnpm 9.15.9.

## Faults
| Date | Fault | Cause | Commit | Checked |
|---|---|---|---|---|
| 12-28 | The edges at the foot of a thread came out as dashes | Outlines were sampled for themselves, not where the mesh beside them has its points, so they dipped under hollow edges. Now the same points | "Outlines run through the points of the mesh" | All 6819 points of an M8 bolt are on its mesh (1468 of 12,874 before) |
| 12-28 | Any step on one part of a large assembly copied the whole of it three to five times: 2 s for a hole, before anything was drawn | Every copy of a body copied its freeform curves and surfaces, the solids a step leaves alone were built apart and copied again beside the result, and the box round a body measured the body once per bulging face | kernel-lab, "Large bodies: what a step leaves alone…" | `a_changed_copy…`; the same step 0.7 s in the app; programs compared, see the commit |
| 12-28 | A body of 108,000 faces cost 384 MB for every state kept of it | Edges and wires had their curves in the faces and their lists for themselves; they are shared until changed | kernel-lab, "Large bodies: what a step leaves alone…" | 85 to 190 MB; programs compared, see the commit |
| 12-28 | A long session on a large body ran into the 4 GB of the browser | A face once described was held for good, with a copy of the body it came from. It goes with the last body that has it | kernel-lab, "Large bodies: what a step leaves alone…" | `faces_go_with_the_last_body_that_has_them`; 60 changes to a body of 90,000 faces: 2682 MB, before over 4096 after 20 |
| 12-28 | After an operation ran out of memory in the middle of the store, nothing could be read any more | The store stayed borrowed. `bz_let_go` gives it back | kernel-lab, "Large bodies: what a step leaves alone…" | `a_store_held_by_an_operation_that_stopped_can_be_read_again` |
| 12-27 | One part of an assembly took up to 38 s to draw, others 1 to 4 s, and seven faces were missing from the picture | One face whose boundary crosses itself in the parameter plane made the mesher begin the whole part again, then draw its faces one by one, with a second of failing attempts for each bad one | kernel-lab, "Drawing: a crossed face…" | `crossed_faces_mesh.rs`; the worst part 1.8 s now, the others 0.03 to 0.8 s, every face drawn |
| 12-27 | A union with spline faces took most of its time limit, so a slower or busy machine refused what another one built (a rib on a cut spring, 3.2 s of 4) | Every edge near a face was searched along all of it, the enclosures of a face were made again for each neighbour, and surfaces were compared as text | kernel-lab, "Freeform unions: an edge that keeps clear…" | `lines_clear_of_a_torus`, `replays.rs`; now 0.9 s |
| 12-27 | A body 100 m wide was not drawn: 20 s, then nothing | A sag of 0.2 mm whatever the size | kernel-lab, "Drawing: very large bodies…" | Bezier's `bench limits` |
| 12-27 | A bore with a countersink stopped the kernel where two seams meet at the start of a circle | One crossing just before the start and one just behind it were taken for two | kernel-lab 1db5211 | `seams_meet.rs` (fails without it); 4723 programs with the same answers |
| 12-27 | After a trap in the engine later calls failed or stopped early | The trap left the time budget and other marks behind | kernel-lab b9424ac | Bezier's `restart.test.ts` |
| 12-27 | Ten parts of a large assembly were missing after the import, without a word | Worn seams; voids whose shell was doubtful. What cannot be read is now named | kernel-lab 4255844 | Tests on both sides; the same file read again |
| 12-27 | Like parts were read once for every place they stand in (197 s) | Nothing was kept between them | kernel-lab 4255844 | 91 s for the same file |
| 12-27 | Meshes had folds or holes at the tip of a cusp | Tolerances that did not follow the size or the place of the face | kernel-lab 93afce6 | `cusp_mesh.rs` |
| 12-27 | Two kernel tests failed on Windows only | Line ends in recorded files, and two tests sharing one file | kernel-lab db30dec | The tests |
| 12-27 | Pointing at or picking the small half of a split lit up the large one, and the move handle stood there | The renderer knew one face per name, the last | 078d9850 | `named-faces.test.ts`, new spec in `multi-body.spec.ts` (fails without it); app: next build |
| 12-27 | A double click on a project card opened it without its last step and spoke of a crash | The second click, during the rebuild of the first, met the note of the first and took it for a crash | "Home: a double click…" | `open-guard.test.ts`, new spec in `open-guard.spec.ts` (fails without it); app: next build |
| 12-27 | A short drag on the orientation cube jumped to a side view | The release cleared the mark that keeps a drag from counting as a click, before the click came | 581bf20c | New spec (fails without it); app: next build |
| 12-27 | The first tap on the cube by touch did nothing | The cube took presses only after the pointer had moved over it | 581bf20c | New spec with touch (fails without it); no touch screen here |
| 12-27 | The cube's Y arm pointed to -Y | Cube space counts Y downward, the arm was drawn along +Y | 581bf20c | New test (fails without it); app: next build |
| 12-27 | After a split, moving, copying, scaling or removing the small half took the large one, or both | A body was named by its first face. Both halves of a cut face keep one name, which stands for the larger piece | "After a split, a step acts on the half that was picked" | `body-owners.test.ts` against bzk; app: Delete on the small half took the large one before, and takes the small one now |
| 12-27 | Exploded view hangs on large models | The panel took the view apart and built it again at every step of the slider; each build went through all edges once per body | "Exploded view: large assemblies…" | `exploded.test.ts`, `wall-thickness.spec.ts` in Chromium; **not yet in the app with the large assembly** |
| 12-27 | `bzk.wasm` held the building machine's home folder (121 places) | Built without `--remap-path-prefix` | "The same kernel, built without…" | Searched the file: none left. Unit tests pass with it |
| 12-28 | The view of a torus from any side never ended, and its outline changed between seen and hidden all along | The size of a body came from its corners; a torus has one, so the steps were of length nothing. Outlines were judged on their chords, a little inside the body, and what turns away by 1e-9 rad counted as turned away | kernel-lab, "A ring can be drawn…" | `a_ring_seen` |
| 12-28 | A closed curve wrapped round a cylinder made one wall for every piece of it | The wrap did not say that the pieces are one curve | same | `a_ring_and_a_kite_round_a_cylinder` |
| 12-28 | Now and then a union was refused for "degenerate mesh contact" | Two meshes lay exactly on each other; it is tried once more with the points moved a little | same | 4723 programs, the same answers |

## Open, with what is known
- `sketch-reopen.test.ts`, "stays on its side…": fails here every time, alone too, with Node 24 and 26. Solver, test and lockfile are the same
  as on `dev`, so the branch is not the cause. Started from (1, 2) the solver answers (0, -30), the mirror solution. In `packages/solver`: the owner's.
- **A single face of a split pair**: a click on the smaller piece gives a name that stands for the larger one, so a step on that face alone (push,
  fillet, sketch on it) may act on the other piece. Read in the code, not yet tried in the app. Names are saved in projects, so a cure needs a change of the
  format: the owner's decision.
- On a 1280 x 800 screen the window opens larger than the desktop and buttons lie behind the taskbar. `preventOverflow` is set, to be looked at in the app.
- S makes a "Scale x1" step at once and Escape leaves it in the history: a slip of the finger is enough.
- Closing the window straight from a project saves no picture for its card; only going Home does.
- White square at the right end of the menu bar in the window that is not maximised.
- 1.6.7 greets with "Bezier 1.5 is here" and "The tour of 1.5".
- A rectangle drawn near grid crossings measures 60.02 x 20.05: no snap to the grid. To be judged.
- A selection stays on the other half after its neighbour was deleted (names in common).
