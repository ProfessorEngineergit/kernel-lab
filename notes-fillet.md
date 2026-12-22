# Fillets and chamfers, second round (dev2)

Code: `kernel/src/gfillet_chain.rs`, `kernel/src/gfillet_chain/*.rs`. Tests: `kernel/tests/blend_ends.rs`,
`blend_runs.rs`. Base: 174b081.

## Results outside the volume range on dev2

Native OCCT run on dev2 fillet and chamfer. All 18 bzk results counted as wrong for their volume are also
counted as wrong for OCCT, with the same volume: the range covers the picked edges, both kernels go on
over the tangent ones. The check is unchanged.

Relative difference of the volumes (tight integration), and of the two imports without a blend:

| case | blend | import |
| --- | --- | --- |
| 72, 2264, 2517 fillet and chamfer; 4067 fillet and chamfer (4e-13); 636 chamfer (4e-14) | below 1e-12 | |
| 3220 chamfer, 1178 fillet, 2369 chamfer | 2e-10, 3e-10, 8e-10 | 2e-13, 8e-11, 7e-10 |
| 1263 chamfer | 2.2e-9 | 2.7e-9 |
| 3299 fillet, chamfer | 1.4e-7 | 1.4e-7 |
| 2416 chamfer | 2.8e-7 | 3.0e-7 |

The last two are above 1e-8, but it is the imports that differ, by the same volume.

2196 (both) and 3614 chamfer pass here and fail for OCCT: the run goes on over an edge this code
refuses, and the direct construction then stops at the picked edge without a word (as 163, 1744, 1832,
2679 on the first set). That is a difference in extent, kept because the task forbids losing a pass;
see "Open".

## Ends: jumps, curved walls, parallel faces

An end walks round the old vertex from one contact line to the other. New alternatives where the next
edge of a face does not reach the blend:

- **Jump.** Two end faces that share only the vertex meet, inside the removed corner, in a line from
  the vertex to the blend: a new edge. Flush faces have no such line; they are parted along any line,
  here halfway across the blend.
- **Wall.** The contact line may run into a wall of any analytic kind. The wall's existing edge with the
  face beside the blend goes on (line, circle, ellipse); two flat faces make a new line.
- **Parallel face.** A face along the blend is left along a ruling, not across a section.

Switches: `BZK_NO_BLEND_JUMP`, `BZK_NO_BLEND_CURVED_WALL`.

Now pass: 602, 1225, 2717 (fillet and chamfer). 2299 (both) is built and equals OCCT to 1e-11 but lies
outside the range, as OCCT's own result does. 2717 equals OCCT to 7.6e-10 (fillet), 6e-15 (chamfer).
OCCT's results for 602 and 1225 are invalid, so only validity and nearness (1e-8 to 6e-4) support them
there; the constructed parts in `blend_ends.rs` have closed forms.

## Holes and bosses in the strip

- Ball: it rolls on the foot of a boss as it does on a hole's rim (one contact on the foot's edge). First
  attempt: pass under the boss like a chamfer. Valid, but 5.9e-5 off OCCT on 1978; dropped.
- Chamfer: no contact to lose. Over a hole the chamfer's plane cuts the hole's wall; under a boss's foot
  a flat overhang remains (`gfillet_chain/over.rs`, switch `BZK_NO_BLEND_OVER`). OCCT fails on these.
- A hole or foot merged into the face's outer boundary (after a blend from the other side) parts the
  face.

Now pass: 1978 fillet (equal to OCCT to 1e-10 at 0.2 to 3 times the size), 1978, 3444 chamfer, and
2820 chamfer on the first set.

Full runs of both development sets after this step (quick build): 1 new pass on the first set, 9 on
the second, none lost, no wrong result other than 2299 above.
