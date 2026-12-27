# Finished when

Measured on one build, kernel and app commit written down.

- [ ] Installer for Windows built with bzk, installed, used for two hours without a crash, a hang or a wrong result.
- [ ] All known faults of `APP.md` closed, each with a test and checked in the real app.
- [ ] The walk done completely twice; the second time brings nothing that loses work, crashes or hangs.
- [ ] Real projects rebuild on bzk like on OCCT, or every difference is explained. If none were provided: said clearly.
- [ ] The large assembly: imported, orbited, one part and all parts moved, exploded, saved, opened again. Times and memory noted.
- [ ] `pnpm check` green. Whole browser suite in Chromium and WebKit: nothing fails that passes on `dev`.
- [ ] Kernel: all tests, nothing lost against c53cea0, unseen models at least 99 % of OCCT's cases in every category, every remaining kind of wrong result explained on
      development models. If 99 % is not reached: the number, and what is missing.
- [ ] `vendor/bzk/bzk.wasm` and the installer contain no user name and no home folder.
- [ ] No path in the app that reaches OCCT while bzk is chosen.
- [ ] `finish/OTHERS.md` complete: what has to be checked on macOS and Linux before a release.
- [ ] `finish/LOG.md`, `STATE.md` and `results.md` current, everything on the working branches.

A box that cannot be ticked stays open with its reason. Ready is what was checked, not what should work.

## Stays with the owner
Merging, version number, release, signing, name and licence of the kernel, posts and published numbers, changes to the checks, `packages/solver`, macOS and Linux on real machines.
