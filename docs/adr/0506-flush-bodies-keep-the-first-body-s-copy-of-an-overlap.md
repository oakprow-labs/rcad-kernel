# 506. Flush bodies keep the first body's copy of an overlap

Status: proposed, 2026-12-31.

## Context

P5-38 takes faces on one plane. PR 505 answers overlaps with one solid on each side. Overlaps with both solids on one side were still refused as `EdgeOnFace`.

## Decision

- Every overlap of two planes is taken. Overlapping cylinder walls are still refused.
- Where both solids are on one side, a union and an intersection keep the first operand's copy and a subtraction keeps neither.
- An arc beside an overlap whose two kept sides are both the first operand's is not cut in the result and not sewn. Any other two kept sides of one operand stay `Unpaired`.
- The overlap is a face with a new ID and both faces as parents, `Merged`. It is found beside the arcs that bound it. An overlap that a line divides is two such faces, and a face they both name is `InPieces`.
- An edge of both operands is `Merged`, also where nothing is sewn.
- An edge of the second operand drawn inside a face of the first is a `Piece` of it with a new ID and that edge as its parent. An end of it that is not on a vertex of the first operand is new, an `IntersectionVertex`, and the second's vertex there is `Removed`. An end on a vertex of the first is `Merged` with the second's vertex there, or the first's `Kept` one if the second has none.
- An uncut edge stores the larger of its own tolerance and that of the second operand's edge.
- The outline of an overlap stays as edges of the result.

The drawn edge departs from docs/design.md, "a face or edge that is kept whole keeps its ID": with the operands in one order such an edge and its vertices are kept whole and get new IDs.

## Rejected

- Keeping the second operand's ID on the drawn edge and vertex: the topology crate has no operation that hands an ID to another entity (the author's own).
- Keeping the ID of one of the two faces for the overlap: it would depend on the order of the operands, and edges and vertices of both already get a new one (PR 454).
- Cutting the arc and sewing the first operand's two sides back: it makes a new edge where the old one can stay (the author's own).
- Merging the faces of one plane in a union: P5-53 is the separate merge operation (docs/plan.md).
- Refusing equal drums for their walls: their walls run away from the shared rim; the rims are what refuse them (the author's own).
- Joining edges that are the tolerance or more apart because the faces beside them are flush: it would widen what counts as one edge (the author's own).

## Consequences

- With the operands swapped, IDs differ on an outline drawn from the second body; the shape and counts do not.
- A body joined with its copy has only new IDs.
- Calls that were `EdgeOnFace` can now be another refusal: `NonManifoldResult`, and `VoidResult` where flush faces shut a cavity.
- Flush planes are compared one by one, edges and corners by their distance. Two planes that meet at an edge, or three at a corner, can each be under the tolerance off while the edges or corners are the tolerance or more apart. Such calls can be refused: `Unsolved` where one box stops short of the other on both planes (two ends apart in the step that splits the faces), else `AmbiguousVertices` or `GuardBandViolation`.
- Where faces are off by exactly the tolerance the call can be refused too.
- Flat caps that share a whole rim stay refused: a curved edge on a curved edge is not taken. P5-39 is where stacked cylinders belong.
- Chains of nearly flush plates that step by half a tolerance or more are refused, with a fault that depends on the order.
- `Body::volume` of a body whose faces are a gap apart is off by the gap times the distance from the origin, as docs/enhancements.md already records.
- Revisit: a caller needs IDs that do not depend on the order of the operands; an operation in `topology` that hands an ID over would be used in `record_history`. It changes IDs that callers may have saved.
- Revisit: a caller needs one face for one plane; P5-53 merges them with no change here. That is cheap.

## Sources

docs/plan.md P5-38, P5-39 and P5-53; docs/design.md on history; `crates/kernel/src/assemble.rs` (`pairs`, `keep_whole`), `crates/kernel/src/assemble/history.rs` (`overlaps`, `tell_overlap`, `tell_drawn`); `crates/kernel/src/assemble/tests/flush.rs`; `crates/kernel/tests/boolean_refusals.rs`; ADR 454, ADR 501, ADR 504, ADR 505. No other kernel was consulted.

Edit (2026-12-31): PR #508. The rules for an overlap now also apply where its outline is a circle or an ellipse: a rim of the second operand drawn inside a face of the first is a `Piece` with a new ID, and an uncut rim stores the larger tolerance. A tool that only stands on the target along a rim leaves no mark on it.

Edit (2027-01-01): PR #PRNUM. A seam is an exception where two walls are one: the second operand's seam inside a wall of the first is marked as only touched, and is not to be drawn there. Walls on one another are still refused, so no answer shows it yet.
