# Next steps

Take the first that can be done. After each: tests, `results.md`, `STATE.md`, commit, push.

## For goal 1

1. **Try it for real.** The biggest unknown. Ask the owner for real Bezier projects (not into the public repository) and rebuild them with
   bzk and with OCCT; compare volume, look and time of every step. Each step that fails becomes a test in
   `kernel/tests/histories/`. Without projects: random histories with a fresh seed (`bench/tools/fuzz/history_fuzz.py`,
   `handover/tools/scripts/go4.sh`), and from now on also histories modelled after tutorials.
2. **Splits, meshes and STEP of unclean files.** 124 of the 140 wrong results on the development sets. The files' edges lie up to 4e-3 off
   their faces, so the volume depends on how it is integrated, in OCCT's import as well. Two parts:
   - The reference. A volume that the reference itself cannot give to 1e-6 cannot judge anyone to 1e-6. Propose to the owner
     (after the measurement) to list such models on a line of their own, for all kernels alike: `bench/tools/unclear.py`,
     `bench/results/unclear.json`, `bench/tools/refspread.cpp`. Do not do it without their consent.
   - The kernel. Models where OCCT agrees with itself but not with us: dev4/3785 (6e-5), 1895, 4024 (2e-5), 88 (7e-6), dev2/2146 (4e-6).
     Single small cones, cylinders and planes differ in area. Not yet known which side is right. Models 1190 and 2934: face and edge
     volume differ by 8e-4 and 2e-4 in both kernels; not looked into.
3. **The 17 refusals** (`tools/refused-occt-solves.txt`):
   - Six blends along rims whose faces are not quite smooth to each other (88 twice, 2238, 2692, 4146, 2444; gaps of 4e-5 to 2e-2). They need
     a real mitre at the joint. Allowing the gap was tried: the face's boundary then crosses itself. See `gfillet_chain.rs`
     (`far`), `gfillet_chain/meet.rs`, `crease.rs`.
   - Holes at the blended edge (3614), a ball that does not fit (1636), a removal whose gap does not close (1824), and single booleans, splits, shells.
   - 1584 shell is none: OCCT returns the body unchanged.
4. **Unsteady browser tests:** OBJ import and Escape in a dimension failed twice with bzk, then passed three of three. Cause unknown. Run each 20
   times on both kernels.
5. **Bezier's `e2e/files/import-leave.spec.ts`** needs a larger file with bzk (2700 boxes in place of 700): the import is over before the test
   can answer. A change for the Bezier repository, so the owner's to make.
6. **Shells.** The weakest operation (about 70 to 80 % of all cases, OCCT 51 to 62 %). Everyday gaps: engraved or raised letters hollowed (39 of 78, pipes round tight curves),
   letters cut through (71 of 78; J: `zeros` in `gshell_hollow.rs` finds one of two crossings where walls stay near each other),
   an L of two boxes opened at one half of its top, layered rounds with corners of three sizes.
7. **Position.** About 25 of 1900 programs are refused in one place or size and solved in another (`bench/tools/fuzz/motions.py`).
8. **Slow steps:** shells of 3227, 3278, 3510, 8181; imports of 997, 2563, 64, 1326; fillets at sharp trailing edges (0.7 to 3.4 s, OCCT 0.2 s);
   booleans of freeform vases; drafts and concave blends are below 10 times OCCT.
9. **Connect what exists:** thicken, sew, fill (`docs/sheets.md`) are not in the adapter.
10. **Full check, then the holdout** (`tools/scripts/chain52.sh`), totals into `STATE.md`. Repeat until the table in `GOALS.md` is met.

## The measurement
A separate Linux machine measures; the owner starts it. `bench/machine.sh` pins the kernel to 4e011ed. When its report arrives (branch
`machine/2026-12-26` or through the owner), write `BENCHMARKS.md`. When the kernel has moved on a lot: agree on a new commit with the owner, change
`kernel=` in `machine.sh`, and only the kernel's half has to be measured again. OCCT's half stays good.
