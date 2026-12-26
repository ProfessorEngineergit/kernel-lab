# Test machine

Set up and checked on 2026-12-25 with commit 1c036d8. The kernel's sources are untouched. OCCT is timed (end of this file), the kernel too: `results/machine-2026-12-26.md`.

| | |
|---|---|
| Processor | Intel Xeon E5-2680 v4 at 2.40 GHz (Broadwell, AVX2), 8 cores, one thread each |
| Kind | virtual machine (KVM); no control over the clock from inside, other guests may disturb timings |
| RAM | 15.5 GiB, 4 GiB swap |
| System | Ubuntu 24.04.4, Linux 7.0.0-56-generic, x86_64 |
| Rust | rustc and cargo 1.101.0, target wasm32-wasip1 |
| C++ | g++ 13.3.0, ld 2.42 |
| Node | 26.15.1 (npm 11.21.3) |
| Native OCCT | 7.6.3 (Ubuntu 7.6.3+dfsg1-7.1build1) |
| occt-wasm | 5.25.1 (installed, not run) |
| FreeCAD | 26.3.0 (AppImage), brings OCCT 8.0.2 and Python 3.13.18 |
| Bezier | 1.6.5 (AppImage); source 784182a in `~/tools/bezier-src`, nothing installed or built there |

## Where things are

No root was available, so everything lies in `~/tools` (Rust in `~/.cargo`, `~/.rustup`). The Ubuntu packages are unpacked
in `~/tools/sysroot`, not installed. Before building or running anything:

    . ~/tools/env.sh

FreeCAD and Bezier start with `~/tools/bin/freecad` and `~/tools/bin/bezier`, or from the menu.

## Build

As in README.md; the scripts are unchanged. Native kernel 566 s and WebAssembly 275 s when built side by side, OCCT runner 6 s,
check tools 30 s. `occt-native/runner` is checked in as a binary: the one built here was tried and is kept in
`~/tools/orig/runner-built-here`, the checked-in one is back in place.

## Check with 31 cases

16 constructed cases and 15 on NIST ctc_01 and ftc_06, ids in `~/tools/logs/ids.txt`, results beside it.

| driver | pass | fail | refused |
|---|---|---|---|
| lab-native | 30 | 0 | 1 |
| lab-wasm-warm | 30 | 0 | 1 |
| occt-native | 24 | 7 | 0 |

- Refused by the kernel: ctc_01 shell ("a face shrinks to nothing"). OCCT fails on it too.
- Failed by OCCT: ctc_01 fuse-turned-copy, cut-shifted-copy, fillet, chamfer, shell, offset-out; ftc_06 draft-face. The
  checked-in runner fails on the same seven. Fillet and chamfer end with "ambiguous pick": the runner cannot tell which edge is meant, so
  they say nothing about OCCT's blends.
- The drivers ran at the same time, with few repetitions: the times in those files are not measurements.

## Open

- ABC is half there: archive.nyu.edu is under maintenance (503, "temporarily offline"), so `corpus/fetch.py` took the models from
  its second source (CADFS on Hugging Face, see the script's head): 244 of 500, each with the manifest's sha256. By set: 50, 50 (dev2), 43
  (dev3), 48 (dev4), 53 (holdout). 4427 of the 8924 cases can run; `--ids ../corpus/_cache/<set>-cases.txt` picks them.
  Totals over these are not comparable with the earlier tables of the whole sets. When NYU is back, the same command fetches the rest.
- Not run: unit tests, Bezier's suite with this kernel, occt-wasm.

## OCCT's half (2026-12-25, 20:04 to about 23:45)

`bash machine.sh occt` at 810a74e, nothing else running but the desktop. Complete for the 4427 cases whose models are here; results in
`bench/machine/occt/` on this machine only.

| set | driver | cases | pass | fail | unsupported |
|---|---|---|---|---|---|
| corpus | native | 1045 | 928 | 117 | 0 |
| holdout | native | 885 | 806 | 79 | 0 |
| dev2 | native | 934 | 858 | 76 | 0 |
| dev3 | native | 753 | 691 | 62 | 0 |
| dev4 | native | 810 | 719 | 91 | 0 |
| corpus | WebAssembly | 1045 | 827 | 81 | 137 |
| holdout | WebAssembly | 885 | 732 | 43 | 110 |

Fails include 17 crashes (native) and 2 cases over the time limit (WebAssembly). No ".done" files: with all ABC models here, the
same command runs the remaining 4497 native cases (and the WebAssembly ones of corpus and holdout).

## Bezier beta with this kernel (2026-12-26)

Bezier's `beta` (f720167, 1.6.6) with `bench/bezier/use-bzk.patch` and the adapter and kernel of fbd370d, built with `VITE_KERNEL=bzk` as
1.6.7-beta.1: `~/tools/beta/Bezier_1.6.7-beta.1_amd64.deb`, sha256 d2658800d26f2772ea306a6be05d75357ed199527e8eab23df503d6d5fe841cb. Not published, not
signed for the updater. Built on Ubuntu 24.04, not in Bezier's 22.04 container: it may not start on older systems.

- Bezier's suite 1912 of 1912, the adapter's 131 of 131.
- The built app loads bzk.wasm and not OCCT's. 80 of 83 browser tests pass on it (shell, rounds, holes, threads, files ...): `import-leave` fails as
  known; `backup-all:39` and `import-grounding:12` fail with OCCT in the same way (the second needs the development server).
- The installed form started and stayed up for 40 s; no modelling by hand in that window.

## The rest of the measurement

Waits for `kernel-lab-modelle.tar.xz` (HANDOVER.md), which is not on this machine. The results so far are kept as `machine/2026-12-26-4e011ed`
(same kernel sources), so `measure` goes on from there. `setup` keeps the checked-in cases: generating those of abc/00000065 anew changed its
fillet and its chamfer.
