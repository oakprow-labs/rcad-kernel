## PR #350 — 2026-12-21

P4-21, part 1: `build_layered` makes a capped solid of one layer, with 3 or more segments, from geometry given to it, and returns it with its change report. Several layers, sheets, and rings of one or two edges follow in their own PRs, so the task's box stays open.
- One routine for every extruded, lofted and swept body. Rejected: one per operation, which repeats the part that is easiest to get wrong (the plan's own alternative).
- The geometry is passed as plain lists: rings (points and edges) and the sides between them (uprights and surfaces). Each edge is a `topology::EdgeGeometry`, which has a p-curve for each side, so a seam's two p-curves on one face will fit without a new type. Rejected: a trait asked for each p-curve by edge and face, as `test-bodies` does, where a seam has two answers to one question.
  Revisit: if a caller has to build large lists only to hand them over; a second constructor could be added without breaking callers.
- Every ring edge runs the way of the ring and every upright runs from start to end. The start ring is drawn and closed, then the first upright, then the end ring, and the other uprights cut off one side each. Each halfedge moves a bounded number of times, so the work grows in step with the segments. Rejected: all uprights first and then the end edges, as `test-bodies` does, which needs the end ring's edges to run backwards.
- Roles carry the layer or ring number, and the report's request index is the segment, or the point where that segment starts, for an upright or a vertex. A cap has no index. Rejected: leaving the number out until there are several layers, which would change the role's shape later.
  Revisit: not cheap once released; changing a role breaks every caller that matches on it.
- The builder guarantees structure only, and the caller runs `validate_geometry`. Rejected: checking inside, which needs a tolerance and repeats the check when an operation makes its own.
  Revisit: when P4-22 calls it; a checked variant can be added beside it.
- Fewer than 3 segments is the named error `TooFewSegments`. Rejected: building them now without the seam and cylinder tests that prove them.
  Revisit: the part that adds one and two segments lowers the minimum.

Sources (lines as of 9b81ea0): docs/plan.md:1439-1459 (P4-21 and its rejected alternative); docs/plan.md:699-717 (P6-1); docs/design.md:213-223 (one change report); docs/drafts/phase-6.md:429 (what an extrude, loft or sweep must report); crates/test-bodies/src/prism.rs (the other operator order); crates/topology/src/euler.rs:16-25 (`EdgeGeometry`). Apart from the plan's own, the rejected options are the author's own, with no source.

Edit (2026-12-22): the minimum is now 1, for a ring of one closed edge, so `TooFewSegments` is only for a start ring with no points.
