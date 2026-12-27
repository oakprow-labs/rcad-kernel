# 457. Show partly merged tasks as in progress on the status page

Status: accepted, 2026-12-27.

## Context

The status page listed phase 4 and the shared tracks task by task, but not phase 5, the phase being worked on. Several tasks have code merged and an unticked box in docs/plan.md.

## Decision

- Phase 5 has its own table, grouped by the plan's stages, and comes first.
- Counts follow the ticked boxes of docs/plan.md. Ready and waiting follow each task's stated dependencies.
- A task with code merged and no tick shows as in progress, with what is left.
- The first boolean of two solids is named as rows P5-1 to P5-32.
- docs/STATUS.md is changed outside a release, for its progress section, the three bullets above it and the "In progress" list, as the owner asked.
- The boolean operation itself stays "missing" in docs/PROGRESS.md while no caller can run one. Its internal steps are one "partial" row.

## Rejected

- Ticking tasks whose code looks complete. The author's own: a tick needs every oracle and boundary, and plan.md is protected.
- Marking the boolean "partial" because its steps exist inside `kernel`. The author's own.
- Leaving phase 5 off until the next release. The author's own.

## Consequences

The tables are written by hand in the repository, so a PR that ticks a box must update them.

Revisit: if the tables drift from plan.md; generate them in a test, as `crates/topology/tests/progress_map.rs` does for the maps.

## Sources

- docs/plan.md, phase 4, shared tracks and phase 5.
- crates/kernel/src/lib.rs (no public boolean).
- crates/topology/tests/progress_map.rs.
