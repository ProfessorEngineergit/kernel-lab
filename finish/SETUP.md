# Set up on Windows

## What the owner provides
- Signed in: Windows, GitHub (with access to the private Bezier repository). Never enter or store a password or token; if one is needed, say so and go on with something else.
- `kernel-lab-modelle.tar.xz`, the test models. They may not be redistributed.
- Copies of real projects, as a backup file from Bezier. They stay outside both repositories.
- One very large assembly as STEP (about 1700 bodies) for speed and memory.

If one of these is missing, everything else can still be done.

## The machine
Windows 11 in a virtual machine, 6 cores, 16 GB of memory, 120 GB disk. A PCI device is passed through, probably a graphics card. Check first:
- `Get-CimInstance Win32_VideoController`: which card, which driver, in use or with an error?
- Does Bezier's window draw with it? Without it, everything is drawn by the processor: faults still count, but speed and smoothness then say nothing about real machines. Note
  in the log which of the two it was.
- Screen, sleep and lock timers must be off, or work stops after a few minutes. Changing them is the owner's to allow.
- Free disk: test traces filled a disk with 40 GB once. Run browser tests with `--trace=off`.

## Tools
Git, Node 22, pnpm 9.15.9 through corepack, Rust with the MSVC toolchain and the target `wasm32-wasip1`, Visual Studio Build Tools (C++), WebView2 (part of
Windows 11), Python 3. Install only what is missing, from the makers' own sources.

## The two checkouts, side by side
```
<work>\kernel-lab    this repository
<work>\bezier-dev    Bezier (private), branch kernel/1.6.7
```
New branches: `windows-finish` here, `windows/finish-1.6.7` in Bezier.

Bezier:
```
pnpm install --frozen-lockfile
pnpm exec playwright install chromium
pnpm check
pnpm --filter @bezier/desktop build
```
`pnpm check` had exactly one failure when this was written, see `APP.md`. Test the installed app from the installer, not the bare exe in `target`.

Kernel and bridge, in Git Bash, from this repository's root:
```bash
cd kernel && cargo test --release && cd ..
cd bezier-adapter/native/bzk-glue
RUSTFLAGS="-C target-feature=+simd128 -C link-arg=--export=__stack_pointer -C link-arg=-zstack-size=8388608" \
  cargo build --release --target wasm32-wasip1
cp target/wasm32-wasip1/release/bzk_glue.wasm ../../../../bezier-dev/vendor/bzk/bzk.wasm
```
Then write the kernel's commit into `vendor/bzk/VERSION`, and commit both together. The build flags matter: without the 8 MB stack large models crash.
Paths of the building machine, with the user's name, end up in the binary. Add `--remap-path-prefix=<home folder>=/build` to `RUSTFLAGS` and check that the
finished file contains no home folder. The one in `kernel/1.6.7` still does: replace it with the first build, it must not be published.
For quick test runs: `CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16`.

Nobody has built the kernel or Bezier with bzk on Windows yet. Faults in the scripts (paths, line endings, shell) are part of the task.

## Comparing with OCCT
The harness in `bench/` with native OCCT was made for Linux. On Windows use the stored results in `handover/tools/baselines` and `last-run`, and build only
`bzk-run`. What needs native OCCT goes on a list for the Linux machine; the owner starts it. The paths in `handover/tools/scripts` have to be replaced first, see
`handover/README.md`.
