# Goals, in this order

## 1. The switch to OCCT in Bezier becomes needless
The owner's bar: modelling with bzk just works. Nobody should have to think about which operation the kernel can do.
The switch may stay in the settings, but nobody should need it.

Done when all of these hold, measured with one and the same kernel:

| | Now | Goal |
|---|---|---|
| OCCT's cases solved on unseen models | 97.7 % | at least 99 %, in every category |
| Counted wrong on unseen models | 41 of 1700 | next to none, each remaining kind explained on development models |
| Lost against the last build | 0 | 0 |
| Methods of Bezier's `Kernel` interface | all implemented | all answer for every input Bezier gives them, none empty |
| Bezier's suite, adapter, browser suite | see README | no test that fails only with bzk |
| Real projects | none tried | the owner's and users' projects rebuild, look right and export |
| Slow steps | a few over 1 s | no everyday step slower than OCCT |

By category on unseen models (OCCT's cases solved): split 168/180, mesh 84/95, step 87/93, cut12 85/87, boolean 520/521,
chamfer 47/48; all others complete. So splits, meshes and STEP round trips hold 29 of the 33 missing cases.

Breadth counts too: Bezier is meant to offer what Shapr3D and Fusion offer. Variable fillets, lofts with tangency and
guides, sweeps with twist, thicken, sew and fill exist in the kernel (`docs/`); not everything is connected.

At the end: `BENCHMARKS.md`, one table per category (native and WebAssembly, solved, wrong, machine, versions, how to
repeat it), fit to be quoted in public.

**Not part of it, the owner does it:** settings page, results page, posts, name, licence.

## 2. FreeCAD and everyone else on OCCT
Functions and reliability at the level FreeCAD has today with OCCT. See [`FREECAD.md`](FREECAD.md). This is far larger than goal 1:
expect months, and deliver in steps that are useful by themselves. Start only when goal 1 is reached.

## 3. Last of all
A tidy, readable repository (PLAN.md, phase 5), with the name and licence the owner has chosen.
