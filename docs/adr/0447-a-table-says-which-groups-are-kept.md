# 447. Two points place a group of faces, and a table says what is kept

Status: accepted, 2026-12-27.

## Context

P5-28 places each connected group of faces of a split operand against the other operand, and says which groups union, intersection and subtraction keep. The plan asks for one well-inside point of each group and a second that must agree. It does not say which body the points are placed against, what else is checked, what happens to a point that is on the other body, or how a subtraction's turned faces are given to the assembly (P5-29). A wrong choice without an error is far worse than a refusal.

## Decision

- **Both points are placed against the other operand as it was before it was split.** It has the same boundary with fewer faces, and its IDs are those that a caller knows.
- **The two points must agree, and the two sides of every arc must not.** The other body's boundary comes through the face at an arc, so equal answers there mean that the arcs or the answers are wrong.
- **A point on the other body, or one that no ray places, is an error at once.** "On" is strictly closer than the tolerance (`<`), as for a point in a solid. The error names the face, the point and what it is on.
- **The table has three answers: keep, turn over, drop.** A union keeps what is outside the other operand, and an intersection what is inside. A subtraction keeps the first operand's groups outside the second, and the second's groups inside the first, turned over.
- **Only the choice is made here.** No face is turned over or removed, and the bodies are only read.
- **Operands turned inside out are not refused here.** `check_operands` does that. The choice is the same for them, and what is kept is inside out too.
- **One `Solid` is kept for all points of one operand,** so that the boxes of its faces are measured once.
- **The errors have a type of their own,** `ChooseError`, private to the crate. The end-to-end boolean turns them into a `BooleanFault`.

## Rejected

All are the author's own.

- Placing the points against the other operand after its faces were split: more faces for each ray, and names that the caller does not know.
- Inverting the second operand first and using the table of an intersection. The result is the same. But the test of a point in a solid gives an inverted body the same inside, so the table would need a second meaning of inside.
- Trying further points of a group when one is on the other body. It is an answer in a place where the bodies nearly lie on each other, which later tasks take up.
- A vote among several points. One that disagrees shows a fault in the arcs, which a majority would hide.
- A search here for faces of the two operands that lie on each other. `new_vertices` refuses them, as an edge of one then lies in the other, and P5-38 and P5-39 write the real test.

## Consequences

- P5-29 gets, for each operand, every group with its side and its choice.
- Two points speak for a whole group. If a step before loses a crossing with all its arcs, the group can be kept or dropped with no error (docs/enhancements.md).
- Cylinders that cross are refused before this step, so the closed forms for two cylinders are for parallel axes.

Revisit: the number of points, if a lost crossing gets as far as this in practice; ask about a point of every face in `placed_groups`. Cheap: nothing public depends on it.

Revisit: the error for a point on the other body, when P5-38 and P5-39 split faces that lie on each other; a group then needs a third side, "on", and the table a column for it. Cheap, for the same reason.

## Sources

- docs/plan.md, P5-28, P5-29, P5-30, P5-38 and P5-39; docs/drafts/phase-5.md, P5-28.
- [PR 303](0303-boolean-results-are-sewn-not-rebuilt.md): the result is sewn from the operands' own faces, so a choice for each face is what the assembly needs.
- [PR 403](0403-a-point-is-in-a-solid-by-the-first-ray-not-in-doubt.md): a point in a solid, and its `Revisit` about the boxes, which this takes up.
- [PR 410](0410-new-vertices-where-edges-meet-faces.md): edges that lie in a face are refused. [PR 432](0432-new-arcs-are-pieces-cut-at-the-new-vertices-and-judged-at.md): the arcs, and what can be missed.
- [PR 305](0305-membership-oracle-with-closed-band.md): the membership oracle of the tests.
- crates/kernel/src/face_groups/choose.rs:91 (`choice`), 124 (`choose_groups`), 146 (`placed_groups`) and 182 (`side_of`); crates/kernel/src/locate_solid.rs:169 (`Solid`) and 208 (`Solid::locate`).
- Tests: crates/kernel/src/face_groups/tests/choose.rs.
- No other kernel was consulted.

Edit (2026-12-30): PR #PRNUM gives a group two more sides, on with the solids on one side and on with one on each, and the table their rows. A point on a face of the other operand is accepted where that pair of faces is listed as overlapping. In a subtraction the two points must now give the same choice, not the same side. The two sides of an arc may be equal where faces are on one another.
