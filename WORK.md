# Work queue

STATE.md holds the current implementation step. PLAN.md defines scope and order.
This table coordinates work. Only the local integrator edits this table.
Keep the table short. Archive completed outcomes in results.md.

| ID | Status | Owner | Scope | Return |
| --- | --- | --- | --- | --- |
| R1a | ready | local | abc/00002464 sphere trim volume | first divergent contribution and fix or isolated blocker |
| I1a | queued | local | abc/00000307 missing parameter curve | implementation after R1 triage |
| W1 | offered | external review | public algorithm research only | short design note using the brief below |
| E1a | queued | local | extrusion inputs and face ancestry | unsupported families and next minimal change |

## Coordination

- Before editing, check both branches, current work, active processes and pending
  changes. Claim one ready row as active with owner, start time and base revision.
  Never overwrite another claim. Only one local writer integrates changes.
- Delegate only independent questions with disjoint scope. Record the question
  and owner. Close the claim when the result is checked. An old timestamp alone
  does not release a claim. Reconcile interrupted work against actual changes.
- At handoff, mark done, blocked with a resumption condition, or ready with the
  next action. Promote the next item from PLAN.md. Keep STATE.md in sync.
- An offer does not mean work has started. External review is optional and never
  blocks local progress. Do not send private files, models, measurements or code.
  Verify returned suggestions independently before using them.

## W1 — standalone public research brief

Using only public Open CASCADE and FreeCAD sources, investigate how a STEP
reader can reconstruct a missing 2D trim curve from a 3D edge on a cylinder
or sphere. Compare analytic inversion with numerical projection. Cover periodic
seams, poles, reversed edges, tolerance checks and when reconstruction should
be refused. Return source links with revisions, an independent algorithm outline,
three synthetic edge cases and one performance risk. No copied source code,
repository access or implementation changes. Limit the response to 500 words.
