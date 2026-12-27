# Finish the kernel in Bezier

The task for a long session on a Windows machine with a screen it can operate. It takes in what `handover/` asked for and adds everything that only shows in the real
app. Date: 2026-12-27.

**Goal:** Bezier runs on bzk alone, without falling back to OCCT, on Windows, macOS and Linux, and is ready to be released. Find the edge cases, fix them,
prove the fix, go on. What remains at the end is written down with its cause.

## Read first
1. `CLAUDE.md` of this repository, then `CLAUDE.md` of the Bezier checkout. Their rules win over this folder.
2. [`SETUP.md`](SETUP.md): the machine, both checkouts, how kernel and app are built.
3. [`APP.md`](APP.md): what to do in the running app, known faults first.
4. [`KERNEL.md`](KERNEL.md): what to do in the kernel.
5. [`DONE.md`](DONE.md): when it is finished, and what stays with the owner.
6. `handover/KNOWLEDGE.md` before the first change to the kernel.

## Order of work
1. Set up, build the desktop app for Windows with bzk, start it, model a part in it. Nothing else counts until this works.
2. The known faults in `APP.md`, part 1.
3. The walk through the whole app, `APP.md`, part 2. Mix in kernel work while builds and tests run.
4. The kernel list in `KERNEL.md`.
5. The full checks in `DONE.md`. Then the walk again with fresh eyes, on the parts that changed most.

Take the fault that would hurt a user most, not the one that is easiest: lost or wrong work first, then crashes and hangs, then refused operations, then slowness,
then looks.

## The loop for every fault
1. Reproduce it in the real app. Write down the steps, what was expected, what happened.
2. Switch the new kernel off in the settings, restart, repeat. Same fault: it is the app's. Gone: it is the kernel's or the bridge's.
3. Find the cause. A test that fails for this reason comes before the fix.
4. The smallest fix that is right on all systems. No `if windows` around a cause that is not understood.
5. Run the tests that touch it, build, repeat the steps of 1 in the real app. Green tests alone do not close a fault.
6. Commit. One line in `finish/LOG.md`: date, fault, cause, commit, how it was checked.

Three attempts without a new insight: write down what is known, leave it open in the log, take the next one.

## Working alone for a long time
- Sessions end without warning. After every fault: commit, push the working branch, update `finish/LOG.md`. A new session starts there.
- Do not stop to report progress. Stop only when everything left needs the owner, and list that in one place.
- Parallel helpers only for work that is truly separate and only reads or measures: searching the code for one pattern, sorting failures, comparing results.
  Only one operates the screen, only one changes the kernel, only one changes the app. Whoever delegates checks the result.
- Never two instances of Bezier at once: they share one data folder.
- Long runs of kernel cases and timings do not go together. Measure on a quiet machine.

## What must not happen
- No fallback to OCCT, visible or hidden. An operation the kernel cannot do is refused with a clear message, and the model stays as it was.
- **Better refused than wrong.** A valid solid is not yet the right one: check volumes in a second way.
- Never loosen a check, skip a test or change a baseline to get green. The holdout set: totals only.
- **This repository is public.** No private models, projects, pictures of them, names, addresses or keys, and no mention of AI tools. Faults found with a private
  project get a small model of their own that shows the same thing.
- Work on own branches. No push to `main`, `dev`, `beta` or `release`, no force-push, no tag, no release, no issue or comment anywhere.
- `packages/solver` in Bezier is the owner's own work: report faults in it, do not change it.
- Never state that bzk beats Parasolid. It was not measured. Factors are over OCCT, with machine and versions.
