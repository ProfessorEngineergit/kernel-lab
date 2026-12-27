# In the kernel

Taken over from `handover/NEXT.md` and `GOALS.md`, in the order that serves Bezier. Details and file names are there.

**Where it stands**, kernel c53cea0: 97.7 % of OCCT's cases solved on 1700 unseen models, 41 counted wrong, 51 refused. On the development sets 17 refused that OCCT solves, 140
counted wrong. Since then solids are moved in place and memory is accounted for (`kernel/src/heap.rs`): 460 of 460 tests pass, the comparison over all cases has not been
repeated.

1. **Compare the present kernel with c53cea0** over the kept programs, byte by byte (`handover/tools/scripts/reg_f.sh`), then the development sets against
   `handover/tools/last-run`. Nothing may be lost. Do this before changing anything.
2. **Everything the app walk brings up.** Each becomes a program in `kernel/tests/histories/` with its volume.
3. **Every method of Bezier's `Kernel` interface answers for every input the app can give it.** Thicken, sew and fill exist (`docs/sheets.md`) but are not in the
   adapter. Look for methods that return something empty or a general message.
4. **The 17 refusals** (`handover/tools/refused-occt-solves.txt`), above all the six blends along rims that are not quite smooth.
5. **Shells**, the weakest operation: 70 to 80 % of all cases. Hollowed letters, bodies opened at part of a face, layered rounds of three sizes at a corner.
6. **Position and size**: about 25 of 1900 programs are refused in one place and solved in another (`bench/tools/fuzz/motions.py`). Always a sign of a tolerance that hangs on
   something it should not.
7. **Unclean STEP files**: 124 of the 140 wrong results on 31 files. The kernel's part: dev4/3785, 1895, 4024, 88, dev2/2146, 1190, 2934. The reference's part needs the owner's
   consent.
8. **Slow steps**: list in `handover/NEXT.md`, 8. No everyday step slower than OCCT, none over a second without a way to cancel.
9. **Edge cases by the row**: one feature, size and position varied through every flush, tangent and equal case. Random histories with a fresh seed
   (`bench/tools/fuzz/history_fuzz.py`).
10. **Stability**: no panic may reach the app, no endless loop, no crash when memory runs out. After an error the kernel must still be usable and the last model intact. Test it by causing each of them.
11. **Meshes at cusps**: a half cylinder with two touching half cylinders cut out (radii a and b, outer radius a + b) has the right volume, but in 13 of 21 variants
    `tessellate_display` fails with "boundary crosses itself in parameter space". Try a:b = 20:30, 25:25, 5:45, 1:49 with height 40 or 10, turned by 0, 0.3 and 1.1 rad; volume pi a b h.
    For a = 0.1, b = 49.9 the boolean itself refuses. All of them must be built and drawn.
12. **A test nobody here wrote**: an adapter for `springcraft-ai/brep-conformance` (JSON lines on stdin and stdout), on top of `bzk-glue`. Run it unchanged, keep the full result, good or bad.
    Do not tune the kernel to single cases of it.
13. **OCCT 8.0**: repeat the comparison against the current OCCT, all 1700 unseen cases with times, one after another on a quiet machine. Make it one command that others can run.

After every change: `cargo test --release`, the programs byte by byte, the development sets for the operation touched. The full check (`chain52.sh`), then the holdout once, only for a
kernel meant to ship. FreeCAD (`handover/FREECAD.md`) is not part of this task.
