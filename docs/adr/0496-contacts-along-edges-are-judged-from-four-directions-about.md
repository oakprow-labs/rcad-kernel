# 496. Contacts along edges are judged from four directions about one tangent

Status: accepted, 2026-12-29.

## Context

P5-37 lets edges of one body run along faces and edges of the other. Each such stretch has to be found once, and it has to be known whether the boundaries cross there or only touch. `passes` finds one place per pair of lines, so it gives a false vertex in the middle of two edges that run together.

## Decision

The private module `edge_contacts` finds the contacts and is not yet used by the boolean.

- A second entry point, `new_vertices_along`, lets straight edges run along the other body. Each end of a lying edge that is not outside the face is a hit, and `passing` is skipped for two straight edges that run together where one of them lies. `new_vertices` adds no new hits and answers as before.
- A contact is a piece of a straight edge between two neighbouring new vertices whose middle is in or on the other body. It is keyed by its two vertices and by what it is on in each operand. A piece in or on the other body with an end that has no vertex is `EdgeOnFace`.
- The four directions into the faces are all taken square to one tangent: that of the edge the stretch is first found along, which is the first operand's where that operand sees it. They alternate if the bodies cross.
- Two faces of one kind (both planes or both cylinders) that leave the contact the same way overlap, and are `EdgeOnFace`, where they are strictly less than the tolerance apart all over the part they share. That part is measured at the rim points of each that lie over the other, and where the two rims cross.
- Two directions of different operands strictly within the angular tolerance, measured by the length of the cross product of the unit vectors, are `TangentContact`.
- Curved edges that share a stretch with a face are refused by the same check as before. A stretch within only a stored tolerance of the face's surface or of the other edge is `EdgeOnFace`.

## Rejected

- Add the ends of lying edges as hits in `new_vertices` too: it could change a vertex that the boolean makes today, and nothing uses them until the contacts are taken (the author's own).
- Overlap by the angle between the directions alone: faces tilted by the tolerance over their width differ by far more than 1e-11 rad, so some edges of one flush face would read as crossing and others as touching (the review of the P5-37 plan).
- Measure the whole rim of the face that reaches less far from the contact: material outside the shared part then decides the answer, and partial overlaps are missed (the review of this change).
- Measure a rectangle along the contact, as wide as the smaller reach: a face with slanted sides does not fill it (the author's own).
- Each pair of directions with its own edge's tangent: edges that lean on one another by under the tolerance differ by more than the angular tolerance (the review of the P5-37 plan).
- Make every contact an arc and judge the groups afterwards: a touching edge leaves a loose chain and one group on both sides (the P5-37 plan).

## Consequences

- Curved and closed contacts are refused whether they touch or cross. This includes two walls of one radius that cross along one ellipse, which can happen with no overlapping faces.
- An edge that is the tolerance or more from a face at the middle of its piece has no contact there.
- A contact at a single point made by a stored tolerance gives no fault here. The change that wires the module in has to keep that refusal.
- Faces with a second shared part where they are farther apart are not taken to overlap.
- See docs/enhancements.md, "Contacts along edges".

Revisit: a model needs a contact on a curved edge, or on the part of a leaning edge that is within the tolerance; extend `stretches` in `crates/kernel/src/edge_contacts.rs`, or cut the edge where it leaves the tolerance in `new_vertices_along`. Cheap while the module is private.

## Sources

- docs/plan.md, task P5-37.
- `crates/kernel/src/new_vertices.rs` (`passing`, `check_lying`) and `crates/kernel/src/new_vertices/approach.rs`.

Edit (2026-12-31): PR #505 and PR #506 answer flat faces that overlap. That two overlapping faces of one kind are `EdgeOnFace` now holds for cylinder walls only.

Edit (2026-12-31): PR #507 lets the search for contacts take a circle or ellipse edge that lies in a flat face, where it is asked to. A contact is then not only a piece of a straight edge: a curved piece is keyed also by where it starts on its edge, and may start and end at one vertex. A boolean does not ask, so curved contacts are still refused there.

Edit (2026-12-31): PR #PRNUM. A boolean now takes the contacts of circle and ellipse edges that lie in flat faces. This replaces "A boolean does not ask, so curved contacts are still refused there" in the paragraph of PR #507. "Curved and closed contacts are refused whether they touch or cross" and the refusal of curved edges that share a stretch with a face now hold for the other curved contacts: along an edge of the other body, in a cylinder's wall, or on a spline edge.
