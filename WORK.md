# Work queue

Read the current row for your role and PLAN.md. Fetch before starting.
Use the designated work branch for each role. Only the local maintainer
advances kernel/integration after review. Never force-push or update main or dev.

| ID | Owner | Status | Next action |
| --- | --- | --- | --- |
| R1a | local | reference discrepancy | Full circle isolated, original check still fails. |
| R1b | local | reference discrepancy | FTC 07 trims and FTC 11 mesh isolated. Both checks still fail. |
| I2a | local | done | Sparse STEP IDs and name cache verified. |
| I1a | web | ready | Reproduce abc/00000307 and recover missing STEP parameter curves with verified bounds. |
| E1a | local | done | Circular and convex polygon taper in the local bridge. |
| E1b | local | done | Tapered annuli and multiple circular holes in a disk. |
| E1c | local | active at 95b6254 | Draft convex polygon profiles with round holes. |

Update only your row. Mark active with the base commit before editing.
Push the claim, then push a focused change with a one-line result or blocker.
Keep evidence in results.md once. Each side updates its own STATE.md section.
Coordinate before touching the same files. If blocked, leave a precise next action.
Use only aggregate holdout results. Never include private models or local data.
