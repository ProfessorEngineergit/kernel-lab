# Log

Newest first: date, fault, cause, commit, how it was checked.
Commits are Bezier's `windows/finish-1.6.7` unless another repository is named.

## Machine
Windows 11 Pro 26200 (virtual), 6 cores, 16 GB, GTX 1650 passed through (driver 595.95, no error). Whether Bezier draws with it: not checked
yet. Work, tools and browsers are on the second disk, the system disk is nearly full. Rust 1.101.0, Visual Studio Build Tools 2022 with SDK
22621, Node 26.13, pnpm 9.15.9.

## Faults
| Date | Fault | Cause | Commit | Checked |
|---|---|---|---|---|
| 12-27 | After a split, moving, copying, scaling or removing the small half took the large one, or both | A body was named by its first face. Both halves of a cut face keep one name, which stands for the larger piece | "After a split, a step acts on the half that was picked" | `body-owners.test.ts` against bzk; **not yet in the app** |
| 12-27 | Exploded view hangs on large models | The panel took the view apart and built it again at every step of the slider; each build went through all edges once per body | "Exploded view: large assemblies…" | `exploded.test.ts`, `wall-thickness.spec.ts` in Chromium; **not yet in the app with the large assembly** |
| 12-27 | `bzk.wasm` held the building machine's home folder (121 places) | Built without `--remap-path-prefix` | "The same kernel, built without…" | Searched the file: none left. Unit tests pass with it |

## Open, with what is known
- `sketch-reopen.test.ts`, "stays on its side…": fails here every time, alone too, with Node 24 and 26. Solver, test and lockfile are the same
  as on `dev`, so the branch is not the cause. Started from (1, 2) the solver answers (0, -30), the mirror solution. In `packages/solver`: the owner's.
- **A single face of a split pair**: a click on the smaller piece gives a name that stands for the larger one, so a step on that face alone (push,
  fillet, sketch on it) may act on the other piece. Read in the code, not yet tried in the app. Names are saved in projects, so a cure needs a change of the
  format: the owner's decision.
