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
| E1a | local | active at 28765ec | Reproduce tapered profile refusal. Start with analytic circles and straight walls. |

Update only your row. Mark active with the base commit before editing.
Push the claim, then push a focused change with a one-line result or blocker.
Keep evidence in results.md once. Each side updates its own STATE.md section.
Coordinate before touching the same files. If blocked, leave a precise next action.
Use only aggregate holdout results. Never include private models or local data.
