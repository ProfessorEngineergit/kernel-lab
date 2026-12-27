# Go on here (2026-12-26)

**For the work inside Bezier on a Windows machine start in [`finish/`](../finish/README.md).** This folder stays the reference for the kernel.

For whoever takes over the kernel in a new session or under another account. Read in this order, about 20 minutes:

1. `CLAUDE.md`: the rules of this repository.
2. This file: where it stands, how to set up, what must not break.
3. [`GOALS.md`](GOALS.md): what the owner wants, in order, with a test for "done".
4. [`NEXT.md`](NEXT.md): the first steps, concretely.
5. [`KNOWLEDGE.md`](KNOWLEDGE.md): what was learned the hard way. Read it before changing the kernel.
6. [`FREECAD.md`](FREECAD.md): only when goal 1 is reached.

To look things up: `STATE.md` (its top part is current), `DESIGN.md` and `docs/` (how the kernel works), `PLAN.md` (order of
work and coverage), `results.md` (every experiment, 7000 lines: search it before trying an idea, it may have failed before).

## Where it stands (kernel of c53cea0)

bzk is a solid modelling kernel in Rust (`kernel/`), without OCCT in it. `bezier-adapter/` puts it behind Bezier's `Kernel`
interface as WebAssembly. OCCT is only used in `bench/`, to compare.

| Check | Result |
|---|---|
| Unit tests | 455 of 455 |
| Development sets, 7293 cases | 17 refused that OCCT solves; 140 counted wrong, 124 of them on 31 unclean STEP files |
| Unseen models (holdout), 1700 cases | 1424 of OCCT's 1457 (97.7 %), 184 of its 243 failures, 41 counted wrong, 51 refused |
| WebAssembly | the same verdict as native in all 7293 |
| Bezier's suite with bzk alone | 1912 of 1912, the adapter's own 131 of 131 |
| Bezier's browser suite with bzk alone | 541 of 554, 2 skipped, 11 failed; sorted out at the end of `results.md`, no fault of the kernel found |
| Speed, quiet Linux machine, kernel 4e011ed, half of the cases | native 22.1 times native OCCT (geometric mean); WebAssembly 13.5 and 14.8 times occt-wasm |

The speed is provisional: 4497 of 8924 cases were missing. No real Bezier projects of users have been tried yet.

## Set up

1. Branch `claude/busy-johnson-gca21j` holds all work. Go on there. Only one session at a time writes to it.
2. **Models.** They may not be redistributed and are not in the repository. The owner has `kernel-lab-modelle.tar.xz` (11 MB, 511
   files). In the repository's root: `tar xJf kernel-lab-modelle.tar.xz`, then
   `python3 corpus/fetch.py`, also with `--dev2`, `--dev3`, `--dev4`, `--holdout`: it checks every file's sha256 and fetches
   only what is missing. Never commit the models.
3. `cd bench && bash machine.sh setup` builds everything (Rust with the target `wasm32-wasip1`, Node, OCCT's development packages).
   It builds kernel 4e011ed for measuring. For work: `cargo build --release` in `kernel/`.
4. Bezier: a checkout with `pnpm install` done and `bench/bezier/use-bzk.patch` applied (made for Bezier's 784182a), then
   `bench/bezier/test.sh <checkout>`.
5. `handover/tools/` was written for a scratch folder `/tmp/kl`, this repository at `/opt/kernel-lab` and Bezier at `/opt/bezier`.
   Replace the paths first: `sed -i 's#/opt/kernel-lab#<here>#g; s#/opt/bezier#<there>#g; s#/tmp/kl#<scratch>#g' handover/tools/scripts/*`
   (in a copy, not in the repository).

### What is in `handover/tools/`
- `programs.tar.xz`: 4723 kept modelling programs. `scripts/reg_f.sh <old> <new> <list>` runs them on two builds `bzk-run-<tag>`
  and compares byte by byte. `programs-all.txt`, `programs-shell-edit-draft.txt`: lists for it.
- `baselines/`: OCCT's results per case. Native: `n4-dev-all`, `n4-dev2`, `n3-dev3`, `n8o-dev4`, `n4-holdout`; occt-wasm: `w3-dev`.
- `last-run/`: bzk's results per case on the four development sets with c53cea0. A new build must not lose any of them.
- `refused-occt-solves.txt`: the 17 refusals. `unclean-models.txt`: the 31 models.
- `scripts/`: `fbw.sh`, `final5.sh` build; `ut.sh` unit tests; `chain52.sh` the whole check in one go; `after7.sh`, `judge.sh`,
  `verd.sh`, `cmp.js` compare all cases of two builds; `lag.cjs`, `wrong.cjs` gaps and wrong results per category; `imp1.sh`, `bal.sh`
  volumes on several ways; `bz.sh` Bezier's suite; `e2e.sh`, `e2e2.sh` browser suite; `gt2d.py` hollowed letters checked
  independently; `proj.sh`, `adapt.sh`, `sk4.sh`, `go4.sh`, `go5.sh` user-like modelling.

## Rules that are easy to break
- **Holdout: totals only.** Never look at a single case of it, never debug on it. It is the only honest number there is.
- Never loosen a check, drop a case or change a baseline to look better. If a check is wrong, correct it for all kernels
  alike, write it down, and ask the owner first.
- Cases and checks stay as they are until the Linux measurement is complete (kernel 4e011ed).
- **Better refused than wrong.** "Valid" is not "right": check volumes independently. OCCT is wrong now and then too.
- No automatic fallback to OCCT, no OCCT in production paths.
- Never claim to beat Parasolid: it was not measured. Write the factor over OCCT.
- The repository is public: no private models, no local data, no personal details. No mention of AI tools.
- Commit and push often, `STATE.md` and `results.md` after every step: sessions end without warning.
