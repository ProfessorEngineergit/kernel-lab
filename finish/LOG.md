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
| 12-27 | Pointing at or picking the small half of a split lit up the large one, and the move handle stood there | The renderer knew one face per name, the last | 078d9850 | `named-faces.test.ts`, new spec in `multi-body.spec.ts` (fails without it); app: next build |
| 12-27 | A double click on a project card opened it without its last step and spoke of a crash | The second click, during the rebuild of the first, met the note of the first and took it for a crash | "Home: a double click…" | `open-guard.test.ts`, new spec in `open-guard.spec.ts` (fails without it); app: next build |
| 12-27 | A short drag on the orientation cube jumped to a side view | The release cleared the mark that keeps a drag from counting as a click, before the click came | 581bf20c | New spec (fails without it); app: next build |
| 12-27 | The first tap on the cube by touch did nothing | The cube took presses only after the pointer had moved over it | 581bf20c | New spec with touch (fails without it); no touch screen here |
| 12-27 | The cube's Y arm pointed to -Y | Cube space counts Y downward, the arm was drawn along +Y | 581bf20c | New test (fails without it); app: next build |
| 12-27 | After a split, moving, copying, scaling or removing the small half took the large one, or both | A body was named by its first face. Both halves of a cut face keep one name, which stands for the larger piece | "After a split, a step acts on the half that was picked" | `body-owners.test.ts` against bzk; app: Delete on the small half took the large one before, and takes the small one now |
| 12-27 | Exploded view hangs on large models | The panel took the view apart and built it again at every step of the slider; each build went through all edges once per body | "Exploded view: large assemblies…" | `exploded.test.ts`, `wall-thickness.spec.ts` in Chromium; **not yet in the app with the large assembly** |
| 12-27 | `bzk.wasm` held the building machine's home folder (121 places) | Built without `--remap-path-prefix` | "The same kernel, built without…" | Searched the file: none left. Unit tests pass with it |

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
