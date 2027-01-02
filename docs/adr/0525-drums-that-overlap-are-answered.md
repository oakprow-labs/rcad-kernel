# 525. Drums that overlap are answered

Status: accepted, 2027-01-02.

## Context

ADR 0524 answers walls of one cylinder with one solid on each side. Walls with both solids on one side, as drums that overlap, were still refused. The choice of faces, assembly and history already treat them as they treat flat faces (ADR 0506).

## Decision

- Walls on one another are taken wherever they are one cylinder (ADR 0518), whichever way they face. A union and an intersection keep the first body's copy, a subtraction neither.
- Walls on one another that are not one stay `EdgeOnFace`.
- The second body's seam is not drawn inside the first body's wall (ADR 0523). Its part outside is a `Piece`, the report says nothing of the rest, and it is `Removed` only if all of it is inside. Its ends stay as vertices on the rims. This is provisional until the owner approves it.
- Tests that pinned a refusal of such a pair keep their names on a wall whose end is cut at a lean inside the shared part.

## Rejected

- Drawing the second body's seam inside the first's wall, as an edge of the second inside a face of the first is drawn (ADR 0506): a seam is where a round wall is cut open to be stored, not a line on the part (the author's own).
- Keeping the second body's copy, or joining the two walls into one of neither: flat faces keep the first's (ADR 0506).
- Deleting or renaming the tests of the lifted refusals (CLAUDE.md, "Tests that go away").

## Consequences

- IDs, and in some calls the counts of vertices and edges, depend on the order of the operands. A drum and a turned copy make 4 vertices, 5 edges and 3 faces.
- Pairs refused before as `EdgeOnFace` can now be refused as `NonManifoldResult`, `VoidResult`, `TangentContact`, `GuardBandViolation`, `ToleranceExceeded` or `Unsolved`.
- Slanted and wavy edges in a shared wall stay refused (docs/enhancements.md).
- Some pairs at about the tolerance are `Unsolved`, with no body (docs/enhancements.md). Radii that differ by exactly the tolerance behave as before.
- Revisit: if callers need the second body's seam, or its history inside the wall; draw it where `parts_nothing` marks it as only touched, in `crates/kernel/src/edge_contacts.rs`. It would change face and edge IDs of results that callers may have saved.

## Sources

- docs/plan.md, P5-39.
- ADR 0505, ADR 0506, ADR 0518, ADR 0523, ADR 0524.
- `crates/kernel/src/edge_contacts.rs` (`lifted`), `crates/kernel/src/assemble/tests/turned_drums.rs`.
