# 501. Two edges on one line that the bodies cross along are one edge

Status: proposed, 2026-12-30.

## Context

ADR 499 and ADR 500 took a crossing contact as an arc where an edge of one operand is inside a face of the other. A contact on an edge of each body stayed `EdgeOnFace`, as where a wedge cuts in from a box's edge, or a box edge is on a drum's seam.

## Decision

- A crossing contact of two straight edges is an arc. Neither operand is split along it. Each gives the halfedge of its cut piece that runs the way of the first's curve.
- The first operand's curve stays. The second's two faces get straight p-curves over that curve, between the ends of their old p-curves, which on a seam are on the right turn. They are turned round where the edges run opposite ways.
- The larger gap between the two p-curves and the curve is stored on the edge if it is the tolerance or more, and past the growth limit it is `ToleranceExceeded`. A tolerance that either operand's edge stored is kept.
- The edge gets a new ID, both operand edges as parents, and `Merged`, as ADR 454 does for vertices.
- Both edges must have both vertices of the stretch. A stretch is found along one edge from its middle, and the other can part from it before the end. That is `EdgeOnFace`.
- Where all four faces are planes, edges may lean on one another, as in ADR 499. Where one is a cylinder's wall, the sine of the angle between the two edges must be strictly less than the angular tolerance, as in ADR 500.

## Rejected

- Keeping the first operand's edge ID: the answer would depend on the order of the operands (ADR 454, for vertices).
- Places for the second's p-curves from the nearest points of the kept curve: on a seam the nearest point does not say which turn (the P5-37 plan, which takes the old p-curve's ends).
- No lean rule on a cylinder: in a random sweep it gave no wrong body and answered about 5,800 more calls, but turned about 400 from `EdgeOnFace`, which names an edge and a face, into `Unsolved` (the author's own).

## Consequences

- Booleans that cross along an edge of each body are answered for all three operations.
- A few calls that were `EdgeOnFace` are now `Unsolved` (14 of 70,968 in one sweep, 18 of 47,286 in one with more leaning edges). Some, mostly in chained calls, are `NonManifoldResult`, where the result would be non-manifold.
- A new ID does not make every outcome independent of the order of the operands: near the tolerance the order can still decide between a body and `Unsolved`.
- A shared stretch shorter than the guard band stays `EdgeOnFace` in the cases tried.
- Curved edges and faces that overlap stay refused.
- Revisit: a model has leaning edges on a wall that must be answered; drop the rule for two edges in `is_arc` in `crates/kernel/src/edge_contacts.rs`. Cheap, as it is private and only turns refusals into answers or `Unsolved`.

## Sources

- docs/plan.md, task P5-37.
- docs/adr, the files of PR 454, PR 499 and PR 500.
- `crates/kernel/src/arc_edges.rs`, `crates/kernel/src/edge_contacts.rs`, `crates/kernel/src/assemble.rs`.
- `crates/kernel/src/assemble/tests/edge_on_edge.rs`, `crates/kernel/src/arc_edges/tests.rs`.

Edit (2026-12-30): PR #505 answers flat faces that overlap with one solid on each side. Under Consequences, "Curved edges and faces that overlap stay refused" now holds for curved edges, for overlaps with both solids on one side, and for cylinder walls.

Edit (2026-12-31): PR #506 answers flat faces that overlap with both solids on one side. "Curved edges and faces that overlap stay refused" now holds for curved edges and for cylinder walls.

Edit (2026-12-31): PR #PRNUM answers circle and ellipse edges that lie in flat faces. "Curved edges and faces that overlap stay refused" now holds for curved edges in cylinder walls or along edges of the other body, for spline edges, and for cylinder walls that overlap.
