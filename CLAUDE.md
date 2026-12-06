# Kernel lab

You have this repository to yourself. Use it to build something nobody has managed so far.

## The dream

An open-source solid modelling kernel that is as reliable as Parasolid and clearly faster. Every
serious CAD tool sits on one of two or three commercial kernels, licensed for a lot of money, closed,
and built on decades-old designs. OpenCascade (OCCT) is the open alternative, but it is slower and
breaks more often on hard cases. A kernel that is open, robust and fast would let anyone build CAD
software, and it would make the tools people already use a lot better.

The kernel is for Bezier, a free and open local-first parametric CAD app
(github.com/ProfessorEngineergit/Bezier, GPL). Bezier runs its kernel as WebAssembly in a worker
inside a desktop webview, on machines from an M1 Max down to old Windows laptops. So "fast" means
fast in WebAssembly as well as natively, and on weak machines too.

## Your freedom

Approach it however you think is best, and be bold:

- Start from a blank page with your own design: a different representation, exact arithmetic where
  it pays off, a fresh take on booleans or fillets, a kernel built for threads and WebAssembly from
  the start, something that has never been tried.
- Or stand on existing open work: OCCT, Truck, Fornjot, Manifold, CGAL, Geogram, robust-predicate
  libraries, recent papers. Combine them, take them apart, keep the good parts.
- Mix both: a new core for the cases that matter most, OCCT for the rest.

Invent, prototype, throw away. An idea that sounds too ambitious is welcome; one that fails and is
written down honestly teaches the next attempt. Choose the language you think fits (Rust, C++, Zig,
anything that compiles to WebAssembly). Think big about the architecture first, then prove it small.

## What success looks like

Measured, never claimed:

1. **Reliable**: on a shared corpus, the share of operations that give a valid solid (closed,
   manifold, oriented, no self-intersections) with the right volume, area and topology is at least
   OCCT's, category by category.
2. **Fast**: at that reliability, time per operation clearly below OCCT's, in WebAssembly and
   natively, single thread and with threads. Report the geometric mean of the speedup.
3. **Useful to Bezier**: it can stand behind the `Kernel` interface in `reference/kernel.ts`
   (copied from Bezier; types in `reference/types.ts`), for at least the operations it covers, with
   OCCT taking the rest.

Build the measure before the kernel:

- `bench/`: a harness that runs every operation on every corpus model, checks the result and times
  it. Baseline: OCCT via the `occt-wasm` npm package, and native OCCT if you can build it here.
- `corpus/`: only public models, fetched by a script, each with source and licence noted. The ABC
  dataset (a sample), the NIST CAD test models, and hard cases you construct yourself: tangent and
  coincident faces, slivers, tiny edges, fillets that eat a face, shells thinner than their fillet.
- Operations, as Bezier uses them: extrude, revolve, loft, sweep, fuse/cut/intersect (also 12 cuts
  at once), fillet and chamfer chains, shell, draft, moving and removing faces, splitting, STEP
  import and export, meshing for display, rebuilding a whole feature history after a small change.

Parasolid cannot be run here. Never write that something beats it; write the measured factor over
OCCT, and cite any published numbers with their source.

## How to work here

- Sessions end without warning. Keep `STATE.md` current after every step: what works, how to run it,
  best numbers, the next concrete step. Commit and push to your working branch often. A new session
  starts by reading this file and `STATE.md`.
- Log every experiment in `results.md`, kept or not: idea, reliability, speed, what you learned.
- Everything must be open source and compatible with a GPL app (MIT, Apache, BSD, LGPL, GPL). Never
  use leaked or proprietary code or documentation of commercial kernels. Note the licence of
  everything you bring in.
- Never loosen a check, drop a case or change a baseline to improve a score.
- No mention of AI tools in commits, code or files.
- Work only in this repository. Do not open issues or pull requests on other repositories.

## First session

Read `reference/kernel.ts`. Sketch the architecture you believe in, in `DESIGN.md`, with the reasons
and the risks. Build the corpus script and the OCCT baseline, commit the first numbers. Then go.
