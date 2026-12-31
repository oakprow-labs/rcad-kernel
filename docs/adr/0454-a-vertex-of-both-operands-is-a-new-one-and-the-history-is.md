# 454. A vertex of both operands is a new one, and the history is checked before it is returned

Status: accepted, 2026-12-27.

## Context

P5-29 asks for an account of a boolean by stable ID: one origin for each entity of the result and one fate for each entity of the operands. Its Decision is which entity is which when two become one. The plan answers that the new one gets a new ID and records both parents. It does not say what a new vertex records, what an edge is that the other operand only touches, or what happens when one number names an entity of each operand.

## Decision

- **A vertex that is one of each operand is a third one.** It gets a new ID, names both as its parents (that of the first operand first), and its entry is `Merged`. This holds where the two are sewn together on an arc. If only one operand has something left there, its vertex is kept and the other is removed.
- **A vertex that only one operand had keeps its ID,** also where it is on an edge or a face of the other, if something of that operand is left there. If nothing is, the vertex is removed, and the new vertex names it as what it is made from.
- **An intersection edge is `Made` from its two operand faces,** and has them as parents. The pieces beside it are not named.
- **A new vertex is `Made` from what each operand has there:** its vertex, else the edges through the point, else the face. This is the rule that `NonManifoldResult` already uses for its names. The vertex of a closed arc that no edge meets is made from the arc's two faces.
- **An edge that was cut is in pieces, also where the other operand only touches it.** The vertex between them is made.
- **A face that is turned over is kept.** Its surface, boundary and ID are the same.
- **What is a piece is told from the IDs of the operand, not from having parents.** An entity that is kept can have parents of a boolean before.
- **The history is a step of its own after the assembly, and always runs `Report::check`.** The report is returned only if the check passes.
- **One number for two entities is refused.** An ID that is in both operands is `SharedOperandId`, and one given to something new that an operand has is `NewEntityReusesId`, both as `AssembleError::History`. One that splitting gave to something new of each operand is `AssembleError::SharedNewId`. What splitting made counts also where it is not in the result. `Report::check` sees only the numbers that the report names, so a piece told as one of the wrong operand, or a new vertex told as a kept one, would pass it.
- **`BooleanResult` holds the report.** Its accessor and `BooleanRole` are private to the crate.

## Rejected

All are the author's own unless a source is named.

- The first operand's vertex stays, with its ID. The answer would then depend on the order of the operands, and the second one's vertex would have no fate but removed, though it is there. docs/plan.md (P5-29) and docs/design.md (an edge merged from two records both) rule it out.
- Merging where only one of the two is in the result. A body that is cut away would then change the ID of a corner that it only touched.
- Naming every face round a new vertex. The faces beside an edge follow from the edge, and the list would change when a neighbour does.
- Joining the two halves of an edge that was only touched. The joined edge has a new ID even so, as `join_edges_kill_vertex` makes a new edge.
- Naming the pieces beside an intersection edge. They exist only in the result, and a report names entities of the operands.
- Telling the operands apart in the report, by a side in `EntityRef`. It is public and is used by every operation, and `check_operands` refuses a number that both have.
- Reading what a piece is of from the parents in the result's body, where splitting gave one number to both (proposed in the review of this PR). It would accept more pairs. But the parents alone do not tell a new piece from an entity that the other operand had, with parents of a boolean before, so that clash needs a refusal all the same.
- Running the check only in debug builds. A wrong history without an error is worse than the time, which is close to linear.
- Numbering parts with the same sources now. The order must not depend on that of the operands and should last when they move a little. The feature tree's rule for names, which is not written yet, has to say that.

## Consequences

- The report has no `Moved` entry: nothing moves in a boolean.
- Two bodies of one saved model that are loaded each with a source of its own are refused if both are split and the new numbers coincide. Loading both with the model's source avoids it.
- Two arcs of one pair of faces, or two points where one edge meets one face, have equal entries (docs/enhancements.md).
- `assemble` on its own leaves the first operand's vertex. Only the body that `record_history` returns has the right IDs.
- A public accessor and the public names of the roles are the owner's to decide.

Revisit: numbers for parts with the same sources, when the feature tree binds to them; a field in `BooleanRole` (crates/kernel/src/boolean.rs), set in `tell_arc` and `tell_new_vertex` (crates/kernel/src/assemble/history.rs). Cheap until the enum is public.

Revisit: an edge that was only touched, if features lose edges by it; do not cut the edge at a vertex that is on no arc, in `split_edges`. Cheap, but it changes the vertices of such results.

Revisit: the refusal of numbers that coincide, if callers often load operands on their own; have `assemble` say which operand each entity came from, and use that in `record_history` in place of the number. Cheap: it only accepts more.

## Sources

- docs/plan.md, P5-6a, P5-29 and P6-1; docs/design.md, "Identity through an operation" and "One change report".
- [PR 164](0164-one-change-report-generic-over-role.md): the report, its fates and its checker. [PR 326](0326-parents-saved-as-id-lists.md) and [PR 448](0448-parent-records-keep-any-list.md): parent records, which only the caller writes.
- [PR 301](0301-split-and-join-make-new-edges.md): split and joined edges are new edges. [PR 303](0303-boolean-results-are-sewn-not-rebuilt.md): the result is sewn. [PR 312](0312-boolean-errors-hand-back-operands.md): the report joins `BooleanResult` as a new field. [PR 313](0313-copy-bodies-without-reusing-ids.md): `renew_id` and copies.
- crates/kernel/src/assemble/history.rs:39 (`tell_arc`), 64 (`tell_vertex`), 98 (`pieces_of`), 126 (`check_new_ids`) and 165 (`record_history`); crates/kernel/src/assemble.rs:278 (`names_at`); crates/kernel/src/boolean.rs:346 (`BooleanRole`) and 360 (`BooleanResult`); crates/topology/src/record.rs:453 (`from_record`) and crates/topology/src/two_bodies.rs:275 (`copy_from`), for IDs of unrelated sources.
- Tests: crates/kernel/src/assemble/tests/history.rs and unrelated_ids.rs.
- No other kernel was consulted.

Edit (2026-12-27): PR #465 makes the boolean public. `BooleanRole` is public, its variants written `IntersectionEdge {}` and `IntersectionVertex {}` so that a number can be added, and `BooleanResult::report` gives the report.

Edit (2026-12-31): PR #PRNUM adds two cases. A face on a face of the other operand with both solids on one side is `Merged` with a new ID. An edge of the second operand drawn inside a face of the first is a `Piece` with a new ID, and its ends that are not on a vertex of the first are new, although edge and vertices may be kept whole.
