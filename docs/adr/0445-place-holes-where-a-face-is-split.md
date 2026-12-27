# 445. A closed curve starts from a lone vertex, and a hole goes to the piece that holds it when the face is split

Status: proposed, 2026-12-27.

## Context

P5-25 ([ADR 0442](0442-split-faces-along-open-chains.md), [ADR 0443](0443-join-holes-before-a-face-falls-apart.md)) splits faces along chains that reach the boundary. It refuses a face that falls apart with a hole on no chain, arcs that never reach the boundary, and one arc from a corner to itself. P5-26 asks for a temporary edge, a closed MEF and KEMH for a curve inside a face, and for PR #22's join, split and cut to place the holes. Open here: when the temporary edge goes, how the side of a hole is decided, and what is refused.

## Decision

- Where no arc that is left reaches a loop, the first one gets its start vertex by MEV from the outer loop, and KEMH takes that edge out at once. The vertex is then a hole of the face with no edges. The other arcs grow from it as from any loop, and the arc that closes the curve is a MEF. The signed areas of the two loops say which one is the disc, as ADR 0443 has it for the loop of a hole.
- The start must be inside the face. Strictly closer than the tolerance (`<`) to a boundary, or off the face, is `NoCorner`.
- An arc with no vertex gets one of its own at the start of its curve. It must be closed in (u, v): a gap of the tolerance or more (`>=`) is `NotOnBoundary`. A curve round a cylinder is split where it meets the seam, and is an error if no vertex says that it does.
- One arc from a corner to itself cuts off either itself or all the rest of the loop. Its two directions at the corner say which: the face is beside the one that comes next. If they are one direction by the angular tolerance it is `ClosedAtCorner`. A spur, an edge to a vertex of its own, tells the two sides of the corner apart and is taken out again.
- Holes are placed each time an arc parts a face, not at the end. So a hole is always on the right face, and only the new piece has to be asked. If holes are in it, the MEF is undone, they are joined to the part that moves, the MEF is made again and they are cut free.
- A hole is in the new piece if its corners and the middles of its edges are. Each is a point of the surface, placed by the exact ray crossing of `locate_in_face` against the loop of the piece alone.
- Two loops are apart only if neither has a corner or an edge middle strictly closer (`<`) to the other than the tolerance, or than what either stores there, and they do not cross or touch in (u, v), as polylines within half the tolerance. At the tolerance they are apart. Both loops are asked, so whether a contact at such a place is refused does not depend on the order of the arcs. The arc that parts the face stores its tolerance before this, so it counts too.
- Where a hole and the new piece are not apart it is `FaceHasHoles`, and where a curve that is closed inside the face and the outer loop are not, `EndsApart`.
- The bound of a signed area also has what the gaps between p-curves at the corners can change. A curve about as thin as those gaps is `SidesUnclear`.
- Nothing is public.

## Rejected

- Keeping the temporary edge until the curve is closed, in the order the plan lists the steps: its shape would need a direction at the vertex, and a wrong one would put the outer loop inside the curve. Without it there is one case for all hole loops. The author's own.
- Placing the holes after all arcs: a hole would have to be moved through several faces, and nested pieces would each hold it. The author's own.
- An operator in `topology` that moves a hole to another face: PR #22 rejected it ([ADR 0022](0022-halfedge-picks-the-new-hole.md)).
- One point of a hole as the witness: a hole that crosses an arc with no vertex would be put on one side without an error. The author's own.
- Only more points on each hole: two triangles can cross with no corner of either in the other. The author's own.
- Asking only the hole for its places, and a closed curve only for its start: a corner of the new piece beside the side of a hole was refused or not by which arc came first. The author's own.
- Checking every new vertex of a closed curve once, before the first is made: it finds the contacts with the boundary, but not those between two closed curves. The author's own.
- Leaving a tie between the two ends of a closed arc to the sign of its area: with both ends in one direction the corner between them has no width, and nothing says what is in it. The author's own.
- Splitting a closed arc in two: one arc is one object for both bodies (docs/plan.md, P5-23).

## Consequences

- A cut that misses a hole, a drum or a tube through a plate, a box sunk into a face and a bar through a wall are split.
- A hole that moves gets a new loop. Its edges and vertices keep their IDs.
- The vertex of an arc that had none is in the body, but not in the list of new vertices. No pair of surfaces that is solved today is known to give such an arc in a boolean.
- Which error a contact gives can depend on the order of the arcs: `NoCorner` if the curve starts there, and else `EndsApart` or `FaceHasHoles`.
- Two loops that are closer than the tolerance only between the places that are tried, and do not cross, are taken as apart with no error. The steps before this one report such a contact.
- A closed curve on a face whose outer loop starts at a pole, such as a ball, is `CornerHasMarker`.
- Limits: docs/enhancements.md, "Split faces: what is refused, and what is only checked at the ends of an arc".

Revisit: if a face on a closed surface has no seam; the side of its holes needs a rule for loops that go round, in `is_in` in `crates/kernel/src/split_faces/pieces.rs`. Cheap, nothing is public or saved.

Revisit: if booleans take surfaces with poles; `start_inside` in the same file needs a corner with no marker, or has to take the marker off and put it back. Cheap, for the same reason.

Revisit: if many holes make this slow; the crossing test compares every pair of segments, and a box for each loop would skip most of them. A few lines in `loops_cross` in `crates/kernel/src/locate.rs`.

## Sources

- docs/plan.md, P5-23, P5-25 and P5-26.
- docs/adr/0022-halfedge-picks-the-new-hole.md, docs/adr/0442-split-faces-along-open-chains.md and docs/adr/0443-join-holes-before-a-face-falls-apart.md.
- crates/topology/src/euler.rs (`make_edge_vertex`, `kill_edge_vertex`, `make_edge_face`, `kill_edge_face`, `make_edge_kill_hole`, `kill_edge_make_hole`), crates/geometry/src/signed_area.rs, crates/numeric/src/orientation.rs (`orient2d`), crates/kernel/src/locate.rs.
- The Euler operators are after Mäntylä, An Introduction to Solid Modeling (1988), as crates/topology/src/euler.rs cites it.
- No other kernel's code was read.
