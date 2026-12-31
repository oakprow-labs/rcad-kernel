# 499. An edge inside a flat face is the arc where the bodies cross there

Status: proposed, 2026-12-30.

## Context

P5-37 passes on the stretches where two bodies only touch. Where they cross along a straight edge of one that is inside a face of the other, the curve of each face pair there is already that edge, and no new arc can be drawn without doubling it.

## Decision

- A crossing contact of an edge of one operand with a face of the other is taken where the face and the two at the edge are planes. Every other crossing stretch stays `EdgeOnFace`: edge on edge, and any with a cylinder.
- Both operands' edges are cut at the new vertices before any face is split. The arc takes the curve and range of the cut piece. On the operand that has it, the arc is that piece's halfedge and nothing is split.
- The other face is split with a straight p-curve between the places of the two ends, drawn in by a rounding where it would leave the plane's domain. The distance from the curve is stored on the edge if it is the tolerance or more.
- Sewing keeps the edge of the operand that had it, whichever operand that is, so it keeps its ID. The history tells it as kept, or as a piece, not as made.
- The contact counts in the parity of arcs at its vertices. It is not kept off by the points that place a group, and keeping both sides of it is judged as for any arc.
- A piece of a split face is told by its ID being new to the operand.

## Rejected

- Making the arc from the curve of two faces and dropping the edge: the operand's edge would lose its ID, and there are two such curves, one for each face at the edge (the author's own).
- Carrying these as `NewArc` values with a place for each operand: a `NewArc` holds the curve of two surfaces with p-curves on both, which does not exist before the edge is cut (the author's own).
- Naming a piece by an arc beside it, as before: a face beside an edge that is an arc is not split, and one with parents from an earlier boolean would be named by its parent (the P5-37 plan).
- A spline of degree one for the p-curve, which ends exactly on its places: a line is enough once it is drawn in (the author's own).
- Leaving out the drawing in or the stored tolerance: a line ending on the side of an extruded block's patch can round to outside it, and vertices that store a looser tolerance let an end be further than the tolerance from the face (the author's own).

## Consequences

- A wedge or a bar sunk into a box to its edges is answered, for all three operations.
- Some calls that were `EdgeOnFace` are now `Unsolved` (1554 of about 77,000, or 2%, in one sweep), most with the edge just under the tolerance off the face and the faces at random angles. The usual cause is `NewArcs(EndWithoutVertex)`, sometimes `MidpointOnBoundary`.
- A lean of under the tolerance gives faces that miss each other by that much, so measures far from the origin are off, as `Body::face_area` documents.
- Where an internal fault of one operand's edge cutting and a refusal of the other's face splitting both occur, the cutting one is now reported.
- Cylinders are still refused, the seam of a drum in the side of a box among them.
- Revisit: a model needs a crossing edge on a cylinder or on another edge; widen `is_arc` in `crates/kernel/src/edge_contacts.rs` and give `line_on` in `crates/kernel/src/arc_edges.rs` the other surface's p-curve. Cheap, as all of this is private.

## Sources

- docs/plan.md, task P5-37.
- `crates/kernel/src/arc_edges.rs`, `crates/kernel/src/edge_contacts.rs`, `crates/kernel/src/face_groups.rs`, `crates/kernel/src/assemble.rs`.
- `crates/kernel/src/assemble/tests/edge_in_face.rs`.

Edit (2026-12-30): PR #500 takes the crossing stretches along a straight edge inside a cylinder's wall, or beside one, too, so a seam in the side of a box is answered. Where a cylinder's wall is at the contact, an edge that leans by the angular tolerance or more stays `EdgeOnFace`, as does a crossing along an edge of each body. The line p-curve is then made on a plane or a cylinder.

Edit (2026-12-30): The limit on a crossing along an edge of each body is gone with PR #501: two straight edges on one line that the bodies cross along are now one edge.

Edit (2026-12-31): PR #PRNUM. A circle or ellipse edge that the bodies cross along inside a flat face is taken too, although a face beside it can be a cylinder's wall. "Every other crossing stretch stays `EdgeOnFace`" no longer holds for it.
