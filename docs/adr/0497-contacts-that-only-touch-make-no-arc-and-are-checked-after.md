# 497. Contacts that only touch make no arc and are checked after the groups are chosen

Status: proposed, 2026-12-30.

## Context

P5-37 finds the stretches where a straight edge runs along a face or an edge of the other body, and whether the bodies cross there. A stretch where they only touch splits no face. The steps of the boolean still met it: the curve of the two faces lies on a face boundary, the point that places a group can fall on it, and a result can keep all four sides of it.

## Decision

- Crossing stretches stay `EdgeOnFace` for now. Touching ones are passed on, on planes and on cylinder walls.
- For a pair of faces with a contact, the part of their curve over the contact's stretch is the contact. It is no arc and is not counted in the parity. It goes by the face pair and the stretch. Where the curve is more than the guard band (`>`) from the edge and both faces are planes that hold it, the call is `EdgeOnFace`. Where a pair has several straight curves, the contact is over the nearest.
- A touching stretch inside a face is kept off by the points that place that face's group, as the places touched at a point are. It is filed under the ID that the face has in the operand, which the pieces of a split face name.
- After the groups are chosen, a contact at which both operands keep a face is `NonManifoldResult`, naming the face or edge of each.
- A straight edge lying in a face's carrier is left to the contacts only if it runs along the face for the guard band or more at the session tolerance, without what an edge stores. A shorter or other stretch of a lying edge is judged as before.
- A piece of an edge that has no vertex at one of its ends is refused only if the edge lies in the face's carrier. One that leaves the carrier is passed over: it is no contact, and the other steps judge the pair without it.

## Rejected

- Skipping a piece only where its middle is within the tolerance of the edge: the curve of a sloping face with the top is about 1.4 times as far from the edge as the edge is from the top, so this fails from about 0.71 tolerances (the author's own).
- Making each contact an arc and looking at the groups after: a touching edge would leave a loose chain and one group on both sides, so the checks of `split_faces` and of the groups would have to be weakened (the author's own).
- Leaving a self-touching result to the vertex check: it does not see a contact whose two ends are on arcs, as a ridge under a face shows (`a_ridge_that_reaches_a_face_from_inside_touches_it`).
- Refusing every piece with no vertex at an end: it refuses long edges that leave a face, which were answered before contacts were looked at (`a_long_edge_that_leaves_a_face_with_no_vertex_there_is_answered`).
- Passing over every such piece, lying ones too: an edge that lies along another and parts from it with no vertex would go on unjudged (the author's own).
- Keeping a separate function for the old vertex step, which refuses every stretch: its tests would no longer check what the boolean does (the author's own).

## Consequences

- Boxes that share part of an edge line, a wedge standing on its edge, a tool whose edge reaches a face from inside, and straight contacts on a drum's wall are answered.
- Faces that meet at under about a hundredth of a radian can still be refused.
- Some calls are `Unsolved` where they were `EdgeOnFace`: nearly flush faces, and a sloping face that meets the other's face about one tolerance from a contact.
- A result with a part thinner than the tolerance at a contact is `NonManifoldResult`, though a body was given for some such pairs before.
- Every boolean now looks for contacts, which adds point-in-face calls.
- Revisit: a caller needs shallow contacts; raise the limit in `Pair::is_contact` in `crates/kernel/src/new_arcs.rs`, with the vertices and the arc ends checked at that distance.

## Sources

- `crates/kernel/src/new_arcs.rs`, `crates/kernel/src/assemble.rs`, `crates/kernel/src/edge_contacts.rs`, `crates/kernel/src/new_vertices.rs`, `crates/kernel/src/new_vertices/lying.rs`.
- `crates/kernel/src/assemble/tests/touching_edges.rs`.

Edit (2026-12-31): PR #507. Where the search for contacts is asked for curved ones, a circle or ellipse edge lying in a flat face is left to the contacts by the same rule as a straight edge. In a boolean the rule still holds for straight edges only. The check after assembly takes the middle of a curved contact from its curve and not from the chord.

Edit (2026-12-31): PR #PRNUM. A circle or ellipse edge in a flat face that the bodies only touch along makes no arc either, in a boolean too. This replaces "In a boolean the rule still holds for straight edges only" in the paragraph of PR #507. The point that places a group is kept off the curve itself, and the check of what touches in a result takes the middle of the contact from the curve.
