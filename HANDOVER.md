# Handover (2026-12-26)

For whoever goes on with the kernel in a new session or under another account. Read `CLAUDE.md`, this file, then the
top of `STATE.md`. Older history: `results.md`. Everything needed is in the repository except the ABC models.

## Set up a new machine or container
1. Branch `claude/busy-johnson-gca21j` holds all work. Work on it, or start your own branch from it.
2. **Models**: they may not be redistributed, so they are not in the repository, and the ABC archive at NYU has been
   offline. The owner has `kernel-lab-modelle.tar.xz` (11 MB, all 511 files). Unpack it in the repository's root:
   `tar xJf kernel-lab-modelle.tar.xz`. `python3 corpus/fetch.py [--dev2|--dev3|--dev4|--holdout]` then checks the sha256 of every
   file and fetches nothing.
3. In `bench/`: `bash machine.sh setup` (needs Rust, the target `wasm32-wasip1`, Node, OCCT's development packages).
4. `bench/handover/` (written for a scratch folder `/tmp/kl`, a checkout at `/opt/kernel-lab` and one of Bezier at
   `/opt/bezier`: replace these paths first):
   - `programs.tar.xz`: 4723 kept modelling programs. Unpack in the scratch folder. `scripts/reg_f.sh <old> <new> <list>`
     compares two builds `bzk-run-<tag>` byte by byte; `programs-shell-edit-draft.txt` and `programs-all.txt` are lists.
   - `baselines/`: OCCT's results. Native: `n4-dev-all`, `n4-dev2`, `n3-dev3`, `n8o-dev4`, `n4-holdout`; `w3-dev`: occt-wasm.
   - `scripts/`: `fbw.sh`, `final5.sh` build; `ut.sh` unit tests; `after7.sh`, `judge.sh`, `verd.sh` compare all cases;
     `bz.sh` Bezier's suite; `e2e.sh` browser suite; `gt2d.py` checks hollowed letters on its own; `lag.cjs` the gaps per
     category; `proj.sh`, `adapt.sh`, `sk4.sh`, `go4.sh`, `go5.sh` user-like tests.

## Rules that are easy to break
- Holdout: totals only, never look at single cases. Never loosen a check, drop a case or change a baseline.
- Cases and checks stay as they are until the measurement is complete. It measures the kernel of 4e011ed.
- Better refused than wrong. "Valid" is not "right": check volumes on their own; OCCT is wrong now and then.
- No automatic fallback to OCCT; the switch in Bezier is for emergencies.
- Before a push: affected unit tests and `reg_f.sh`; from time to time the full check (all unit tests, 7293 cases, Bezier).

## Where it stands
- Measured on a quiet Linux machine (16 GB), about half of the cases (4427 of 8924, as models were missing):
  native 22.1 times as fast as native OCCT (geometric mean), 99.1 % of OCCT's cases solved, 336 of its 425 failures,
  38 wrong, 88 refused. WebAssembly 13.5 (corpus) and 14.8 (holdout) times. Provisional until the rest is measured.
- Bezier's own suite passes with bzk alone, the adapter too (131).
- Full check of 1390333: 454 unit tests; 7293 cases, one lost (dev4/00001500 fillet, mended since), two won.

## Next, in this order
1. **About 30 models whose import has another volume than OCCT's import** (2326, 2710, 3475, 4058, 1244, 3935, 1895, 2843,
   3619, 2934, 3785 ...). They make up 100 of the 135 wrong results on the development sets, as splits, display meshes
   and STEP round trips of the same model all count. Our volume is the same in all three. List: `scripts/lag.cjs`. Find
   out per model which volume is right (edges off their faces? a face read differently?), then mend the import, or
   note in `results.md` why OCCT's is wrong.
2. Hollowed letters (`gshell_halves::unfolded`, `gshell_hollow::upright`, `level`): cut right through 71 of 78, all with
   the right volume. Open: sans J R s &, serif & j t. J: where the moved wall is within `near` of its neighbour over a
   stretch, `zeros` finds only one of two crossings. Engraved or raised letters: 39 of 78 (pipes round tight curves).
3. Final checks with the last kernel: browser suite, WebAssembly, unseen models (totals).
4. When the measurement is complete: `BENCHMARKS.md`, per category, for the announcement; models without a clear
   volume (`bench/results/unclear.json`) on a line of their own.
5. Only then: functions OCCT has and bzk has not (FreeCAD). Last: name, licence (the owner decides), tidy repository.
