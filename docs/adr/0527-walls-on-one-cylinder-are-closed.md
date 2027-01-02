# 527. Faces on one cylinder are closed with slanted and wavy edges still refused

Status: accepted, 2027-01-02.

## Context

P5-39 names an oracle, the volumes of stacked and turned cylinders, and boundaries, radii and axes off by the tolerance. Tests meet both. A wall with an ellipse or spline edge inside the part that two walls share is still refused as `EdgeOnFace`.

## Decision

- P5-39 is ticked. What is left is listed in docs/enhancements.md under "Walls on one cylinder: what is still refused".
- `EdgeOnFace` and `CoincidentFaces` no longer name P5-39 as lifting them.
- The refusals a caller is most likely to meet are pinned through the public `boolean`.

## Rejected

- Keeping the box open until slanted and wavy edges are answered: they need fitted p-curves on walls, which neither the task's oracle nor its boundaries ask for (the author's own).
- Naming another task in the two doc comments as lifting these refusals: no task in docs/plan.md covers the slanted and wavy edges (the author's own).

## Consequences

- A pipe cut at a lean or drilled across inside an equal pipe is still refused.
- Revisit: if callers need such walls; add a task to docs/plan.md for slanted and wavy edges in shared walls, and answer them in `crates/kernel/src/new_vertices.rs`, `edge_contacts.rs` and `arc_edges.rs`.

## Sources

- docs/plan.md, P5-39.
- ADR 0524, ADR 0525.
- `crates/kernel/tests/boolean_refusals.rs`, `crates/kernel/src/assemble/tests/`, `crates/kernel/src/edge_contacts/tests/walls.rs`.
