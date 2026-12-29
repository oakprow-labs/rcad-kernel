# 493. A point that places a body keeps clear of where the other one touches it

Status: accepted, 2026-12-29.

## Context

The boolean tells whether a group of faces is inside the other body by placing two points of it, and takes each well inside a face, 16 tolerances (`>=`) from its edges and vertices. A corner of the other body that rests inside a face leaves no edge or vertex there, and the middle of a face is where the search looks first. A point on the touch is on the other body, so the boolean gave no result. Which faces are searched goes by size and then by ID, so the outcome could depend on how a body was built.

## Decision

`split_faces` lists the new vertices that have no vertex on its body, with the faces each is on, by the ID in the operand. The search for a point keeps away from them as from vertices, in the new vertex's tolerance if that is larger than the session's. A piece of a split face keeps away from all the places of that face.

Only points are listed. Straight segments, for edges that only touch, are added when something produces them.

## Rejected

- Trying another point when one is found to be on the other body: a point a little off a touch can still be placed by rounding, and the 16 tolerances would not hold. The author's own.
- Passing the places to `choose_groups` and `face_groups` as new parameters: `split_faces` already has the new vertices and knows which have no vertex on the body. The author's own.
- Telling each piece of a split face only the places in it: it needs a point-in-face test for each, and a place in another piece is beyond this piece's boundary, so it takes nothing that matters away. The author's own.

## Consequences

A face whose only well inside places are touched gives no point, and if the group has no other face the boolean gives no result (`NoInsidePoint` inside, `Unsolved` to a caller).

Revisit: edges that only touch a face without crossing it (a later part of P5-37) need segments in the same list; `Outline::keep_off` in `face_groups/inside.rs` is where. Cheap to change: nothing public or stored.

## Sources

- docs/plan.md, P5-37.
- `crates/kernel/src/split_faces.rs`, `crates/kernel/src/face_groups.rs`, `crates/kernel/src/face_groups/inside.rs`.