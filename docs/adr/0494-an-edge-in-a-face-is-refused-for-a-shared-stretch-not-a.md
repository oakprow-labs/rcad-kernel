# 494. An edge in a face is refused for a shared stretch, not a shared point

Status: proposed, 2026-12-29.

## Context

`new_vertices` refused, as `EdgeOnFace`, every edge lying in the carrier of a face of the other body that reached the face at all. Bodies that only touch at points, such as two boxes with one corner in common, got no answer. The later steps already take such a contact as a vertex.

## Decision

- Where the earlier check finds a contact, the edge is cut wherever `intersect_curve_curve`, at the tolerance of the call, has it meet an edge around the face.
- A stretch that it reports along such an edge is refused; it reports none shorter than the tolerance. So is any piece, not shorter than the tolerance, whose middle is not outside the face. A piece strictly shorter (`<`) is skipped, so that two cuts that differ by rounding at a corner do not count as a piece.
- A contact that no such meeting is strictly within the tolerance of exists through a stored tolerance alone, and is refused. So is a pair that `intersect_curve_curve` cannot intersect, such as a curve not on the surface at the tolerance of the call. A spent budget is `BudgetExceeded`.
- An edge for which the earlier check finds no contact goes on as before, without being cut. `passing` is unchanged.

## Rejected

- Refusing on any piece whose middle is not outside, however short: in turned placements the two cuts at a corner and the edge's own end differ by rounding, and the sliver between them is on the corner. The author's own.
- Judging loose contacts at the stored tolerance: the later steps would have to take the same vertex, and a wrong reading makes a wrong body. The author's own.
- Cutting every lying edge, also those with no contact: it could only add refusals. The author's own.

## Consequences

- Boxes that share one corner give an empty intersection, the first box from a subtraction, and `NonManifoldResult` from the union.
- The edge and face that `EdgeOnFace` names can change, since a pair that only touches at a point is no longer the first refused.
- Some pairs that now pass this check are refused later, flat-sided bodies as well as round ones: as `TangentContact` for rims that touch where the walls do, as `AmbiguousVertices` or `GuardBandViolation`, or as `Unsolved` (an internal failure, such as no point found inside a piece of a face). Each hands the operands back.
- Some single-point contacts are still refused; see docs/enhancements.md.

Revisit: when shared stretches are answered (the rest of P5-37); `shares_only_points` in `crates/kernel/src/new_vertices/lying.rs` would then return the pieces in place of a yes or no. Cheap to change: nothing public depends on it.

## Sources

- `docs/plan.md`, P5-37.
- `crates/intersect/src/curve_curve.rs`, `intersect_curve_curve`, which says that a part exactly as long as the tolerance is a stretch and a shorter one a point.
- `crates/kernel/src/new_vertices.rs`, `check_lying`, and `crates/kernel/src/new_vertices/lying.rs`.

Edit (2026-12-31): PR #PRNUM. A shared stretch of a circle or ellipse edge in a flat face is no longer refused by this check: the edge goes on and is judged as a contact.
