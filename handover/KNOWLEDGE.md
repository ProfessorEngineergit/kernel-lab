# What was learned

## How to work on this kernel
- **Look for a cause, not a tolerance.** Nearly every tolerance that was widened to pass one case broke another, often as a valid but wrong solid.
- **A new way of doing something comes after the old ones** and only where they refuse, or it must be compared over all cases.
- **Compare byte by byte** (`reg_f.sh`). The kernel is deterministic: a change that should not matter must not change a byte.
- **Check volumes by a second way**: along edges (`bench/tools/edgevol`) and over faces (`tightvol`); whole = part + part; plane outlines
  by hand (`gt2d.py`). Agreement with OCCT is no proof, disagreement no fault.
- **Test rows, not cases**: one feature with sizes, positions and orders varied systematically finds more than hundreds of random models. Sizes that
  end exactly at something (flush, tangent, equal radii) find the most.
- Every solved case becomes a program in `kernel/tests/histories/` with its volume.
- Work on experiments in a git worktree, so that the main checkout stays clean and can be tested meanwhile.
- Timings only on a quiet machine. Run other things at four cases at a time.

## The usual traps
- OCCT's default volume integration errs by up to 1e-3 on spline faces; its mesh folds on slivers; `BRepCheck` calls voids misplaced though all
  their points lie inside (2920, 3052); its face pushes are often empty bodies and its removals often the unchanged solid.
- STEP files: edges off their faces, missing or shifted parameter curves, seams, poles, apexes, shells inside out. Healing one file must not change
  another: run all 511 models after any change in `stepin`.
- Boundaries that cross themselves in parameter space are the commonest sign of a wrong branch upstream. Do not repair the boundary.
- When a result is refused, the message names the last check, not the cause. `BZK_DEBUG=1`, `BZK_DEBUG_BLEND`, `BZK_DEBUG_SHELL`, `BZK_DEBUG_HEAL`,
  `BZK_DEBUG_PAIR="Face(1) Pipe(2)"`, `BZK_TIME`, `BZK_PRINT_VOL` show it. `BZK_NO_…` switches turn single ways off.
- Use `BZK_APP=1` in the runner to get what the app gets.
- A test server that is still shutting down, or a leftover `.done` file, makes a comparison look finished. Look at the log before
  believing "no failures".

## Run a single case
```bash
cd bench
BENCH_SET=dev4 node src/dump.ts dev4/00001500/fillet 1 > /tmp/a.in
../kernel/target/release/bzk-run ../corpus /tmp/a.brep < /tmp/a.in      # ok <ms> 1, or: unsupported <reason>
occt-native/runner ../corpus /tmp/b.brep < /tmp/a.in
tools/brepcheck /tmp/a.brep; tools/edgevol /tmp/a.brep; tools/tightvol /tmp/a.brep; tools/shells /tmp/a.brep 1
```
The sets are `corpus`, `dev2`, `dev3`, `dev4` (look at anything) and `holdout` (totals only).

## Where things are in `kernel/src`
| | |
|---|---|
| Booleans | `gbool.rs` with `gbool/overlay.rs` (faces lying on each other), `gxsect.rs` (exact sections), `gtouch.rs`, `gcontact.rs` |
| Splits | `gsplit.rs`; the check of the halves is `gcheck.rs::check_partition` |
| Blends | `gfillet.rs` decides the way; `gfillet_chain/` runs of edges, corners (`meet.rs`), creases, free sections; `gfillet_cut/` blends cut as bodies |
| Shells | `gshell.rs` decides the way; `gshell_hollow.rs`, `gshell_free.rs`, `gshell_halves.rs` and others; `gshell_check.rs` |
| Direct edits | `gedit.rs`, `gedit/cells.rs`, `gunround.rs`, `gcavity.rs` |
| Construction | `gcreate/`, `lathe.rs`, `prism.rs` (docs/loft-sweep.md) |
| Files | `stepin/`, `stepout/`, `iges.rs` |
| Display, mass | `tess.rs`, `gmass.rs`, `gdraw.rs` |
| Command line | `bin/bzk-run.rs`; the program format is noted there |

## Tried and dropped
Search `results.md` for "Not kept", "Tried and" and "dropped". Among them: a coarser guide mesh for the sign, local refinement of the guide mesh, coarser
sampling of sections (4106 becomes invalid), letting splits pass whose halves differ by the file's own gaps, wasm-opt (no gain),
allowing gaps at blend joints.
