# In the running app

"Seen" means it was observed. "Suspected" means nobody has proved it yet.

## 1. Known faults

| Fault | What is known |
|---|---|
| **Exploded view hangs** on large models | Seen. `packages/renderer/src/exploded.ts`: `edgesOf` goes through all edges of the model once for every body, with a set of point keys. Also separate drawing objects for every body and a key joined from all faces at every move of the slider. Assign edges to bodies once, move bodies by matrix. |
| **Select all, then move, leaves parts behind** | Seen, with a drag over everything and probably with Ctrl+A. Suspected: `faceRefsOf` in `apps/studio/src/use-selection.ts` drops faces without a reference, so a body can be left out. Selection of whole bodies should not hang on every face having a name. Check afterwards: moved, undone, redone, saved, opened again. |
| **Lag that builds up** while working | Seen, no steps yet. Repeat one action 200 times (move, undo, select, change workspace) and log time per action, memory, number of geometries and listeners. |
| **Moving the whole model or many parts** is slow | Seen in the code: only few parts use the quick path (`follow-display.ts`), everything else is meshed and sent again. |
| **Memory** | Seen on macOS: 9 to 10 GB with about 1700 bodies. A machine with 8 or 16 GB must survive it. Find who holds what: kernel, worker, scene, picking trees, history. |
| `packages/core/src/sketch-reopen.test.ts`, "stays on its side…" fails | Fails on this branch, passes on `dev` with the same source. Cause unknown. Find it; if it is in `packages/solver`, report it, do not change it. |
| Unsteady browser tests in Chromium | `image:64`, `library:32`, `workspace-corrections:11` (also on `dev`). Run each 20 times on both kernels. |

The last complete browser run was before the latest fixes. Do a new one early. Specs that import source files work only against the dev server, not
against a built app. Set `VITE_FILM_URL=` when building for tests, or the first-start film covers the page.

## 2. The walk

Go through the app as a person would, with mouse and keyboard, for hours. Every tool in every workspace at least once, with values that make trouble: 0, negative,
very small, very large, exactly flush, tangent. After every step: does it look right, is the volume right, does undo bring back exactly what was there?

1. **First start**: installer, warning, film, first project, second start, uninstall, update over an older version with projects in it.
2. **Projects**: new, rename, copy, delete, search, back up all, restore. Close in the middle of an operation, end the process, start again. Full disk, folder with umlauts, spaces and a long path.
3. **Sketch**: every tool, constraints, dimensions, open and crossing outlines, sketch on a face, sketch after its face has changed.
4. **Model**: extrude (all ends, taper), revolve, sweep, loft, booleans, fillet, chamfer, shell, draft, split, pattern, mirror, move, push and pull, delete a face, threads and holes. Then change the first
   feature of a long history and rebuild all.
5. **Selection**: click, double-click, frame in both directions, Shift for a range, Ctrl to add, Ctrl+A, list and view in step, hidden and locked parts.
6. **View**: orbit, pan, zoom with mouse, trackpad and touch, view cube, orthographic and centred, sections, exploded, transparency. Edges: none missing, none flickering, none that stay behind after a move.
7. **Files**: STEP, IGES, STL, OBJ, 3MF, DXF, SVG, pictures: in, out, in again, compare. Drag into the window, cancel, two at once, damaged file, very large file, leave the project during an import.
8. **Drawings, Visualize, Simulation, Learn, settings, collaboration**: every page opened, used, closed. Drawings after a change to the model.
9. **Kernel switch**: off and on again, same project on both, same look and volume.
10. **Long use**: one project worked on for two hours without a restart. Then sleep and wake, another screen scale, window at its smallest and across two scales.

**Projects made at random.** Write a small program that models like a person (sketch, extrude, fillet, cut, change, undo) from a seed, for the app and not just the
kernel. Let it run while nobody works. Every failure is kept with its seed.

**Real projects.** Rebuild every copy the owner provides with both kernels. Compare volume, number of bodies and faces, look, and time for each step. This is the most telling test there is and
nobody has done it. Reports about them stay out of this repository.

## 3. Windows itself
- Blur and transparency of panels fall back to a plain surface; flicker at the lower edge of Visualize.
- Ctrl instead of Cmd in every shortcut and every text. AltGr on German keyboards must not trigger shortcuts.
- Installer: Chrome and a virus scanner have flagged it. It is not signed. Gather facts (what is reported, by whom, for which file), decide nothing.
- Scaling at 100, 125, 150 and 200 percent; touch; dark and light.
- Start time, time to import, time from letting go to finished, frames while orbiting: with and without the graphics card, both kernels.

## 4. macOS and Linux
Neither can be tried here. Keep `finish/OTHERS.md`: for every change to view, input or timing one line on what has to be looked at there. macOS and Linux draw with WebKit, so also
run `playwright test --project=webkit` for those changes; it is close to the real thing, not the same. Known unsteady there: `backup-all:39`, `image:171`,
`image:301`, `edge-hover:254`, `items-tree:83`, `inspection-lifecycle:5`.

Looks: change no design on the way. A fault in the looks is fixed with what the app already has.
