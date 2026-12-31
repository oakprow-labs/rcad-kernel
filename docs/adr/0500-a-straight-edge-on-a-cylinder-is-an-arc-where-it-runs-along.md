# 500. A straight edge on a cylinder is an arc where it runs along the face

Status: proposed, 2026-12-30.

## Context

ADR 499 took a crossing contact as an arc only where the face and the two faces beside the edge are planes. A drum's seam in the side of a box, and an edge of a box that is a ruling of a drum's wall, were `EdgeOnFace`. P5-37 asks for both.

## Decision

- A crossing contact of a straight edge of one operand inside a face of the other is an arc. Contacts exist only on planes and cylinders.
- Where that face, or one beside the edge, is a cylinder's wall, the edge must run along the face: the sine of its angle to the plane, or to the axis of the cylinder, is strictly less than the angular tolerance. Otherwise it stays `EdgeOnFace`. An edge that leans is left by the lines in which the faces cross, and was seen to end as `Unsolved` from a lean of 0.06 of the linear tolerance.
- Contacts with three planes are as in ADR 499, lean and all.
- A crossing along an edge of each operand stays `EdgeOnFace`.
- The straight p-curve is made between the nearest points of the two ends on the plane or the cylinder. The ruling is inside the face, so both are on the turn of the face's domain.
- Two cylinders are taken as a cylinder and a plane are: the seam of one drum on the wall of a parallel one is answered.
- A tangent wall stays `TangentContact`. Circle, ellipse and spline edges stay `EdgeOnFace`. This is a limit, not a proof that nothing crosses there: two walls of one radius can cross along one ellipse, as at a mitred joint, and that call is refused.

## Rejected

- Taking every contact whose middle is within the tolerance, lean and all: leaning edges ended as `Unsolved`, which names no edge or face (the author's own).
- A lean bounded by a part of the linear tolerance: no part of it was found under which a tilted seam or drum was always solved (the author's own).
- Keeping two cylinders refused: it needs a check of its own, for cases that the same code answers (the author's own).
- Taking the p-curve from the intersection of the two surfaces: the arc would not have the parameters of the edge it keeps (the author's own, following ADR 499).

## Consequences

- An edge that leans by the angular tolerance or more on a wall, or beside one, is refused even where all of it is within the linear tolerance of the face.
- Some calls that were `EdgeOnFace` are now `Unsolved`: `OddVertex`, mostly where faces meet at a few degrees, and `EndsApart` or `EndWithoutVertex` where the edge is near the tolerance off the face at a rim or a seam. Rarely it is another kind of `Unsolved`, such as `MidpointOnBoundary` or `NoInsidePoint`, or `TangentContact`. docs/enhancements.md records both.
- Revisit: a model has a leaning edge that must be answered; solve the lines in which the faces cross where they leave the edge, then loosen `is_arc` in `crates/kernel/src/edge_contacts.rs`. Cheap to change, as all of this is private.
- Revisit: a model needs a crossing along an edge of each body (P5-37, the next part) or along a curved edge; widen `is_arc` and give `contact_edges` in `crates/kernel/src/arc_edges.rs` the second edge.

## Sources

- docs/plan.md, task P5-37.
- docs/adr, the file of PR 499.
- `crates/kernel/src/arc_edges.rs`, `crates/kernel/src/edge_contacts.rs`.
- `crates/kernel/src/assemble/tests/edge_in_face.rs`, `crates/kernel/src/edge_contacts/tests.rs`.

Edit (2026-12-30): The limit on a crossing along an edge of each operand is gone with PR #501: two straight edges on one line that the bodies cross along are now one edge.

Edit (2026-12-31): PR #507 lets `is_arc` accept a circle or ellipse edge that lies in a flat face. A boolean does not look for such contacts yet, so `contact_edges` is still to do.

Edit (2026-12-31): PR #PRNUM answers circle and ellipse edges that lie in flat faces: a boolean looks for their contacts and makes their edges. This replaces "A boolean does not look for such contacts yet, so `contact_edges` is still to do" in the paragraph of PR #507. "Circle, ellipse and spline edges stay `EdgeOnFace`" now holds for spline edges, for rims in a cylinder's wall and for curved edges along an edge of the other body.
