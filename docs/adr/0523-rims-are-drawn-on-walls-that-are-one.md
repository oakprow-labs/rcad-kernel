# 523. Rims are drawn on walls that are one, and seams part nothing

Status: accepted, 2027-01-01.

## Context

ADR 0520 finds rims that lie inside walls, and ADR 0518 says when two walls are one. Before such walls can be answered, a rim in a wall needs a p-curve on it, and the seams, which only cut a round wall open for storage, must not be asked to part the inside of the other body from its outside.

## Decision

- A rim inside a wall is drawn as the straight p-curve of the circle about the wall's axis, moved by whole turns so that its middle is on the face's turn, between the true places of its two ends. The gap is bounded as for a rim on a rim (ADR 0516), stored from the tolerance on, and `ToleranceExceeded` over the largest that an edge may store. In a wall that is not one with a wall beside the rim it is `EdgeOnFace`.
- A contact parts nothing if all four labels are On, every listed pair is the same pair of faces, and those are walls that are one. With a seam inside the other's wall it is only touched, in every operation. A seam on a seam stays an arc and is not asked whether it leans. A straight edge between two different faces is an arc as before.
- One group may be on both sides of an arc whose two labels are the same On.
- The second body's seam is not drawn inside the first body's wall, although ADR 0506 draws an edge of the second inside a face of the first. This is provisional until the owner approves it.

## Rejected

- Drawing the second body's seam inside the first's wall, as ADR 0506 does with an edge: a seam is where a round wall is cut open to be stored, not a line on the part (the author's own).
- Asking the labels only: the edge between the two faces of a wall in two halves is all On too, and is a real edge (the author's own).
- Taking flat faces into the same rule: they have no seams, and their answers are live (the author's own).
- A new field on the contact for "parts nothing": it is worked out from the contact where it is needed (the author's own).
- Letting one group be on both sides of any arc with two On labels: labels that differ mean that something is parted (the author's own).
- The one height of the closed form for a leaning rim: its two ends have two heights (the author's own).

## Consequences

- No answer of a boolean changes: walls on one another are still refused.
- The check that every arc has two groups beside it no longer covers an arc that is labelled the same On on both sides.
- `walls_leave_together` still refuses a rim on a rim whose walls leave it the same way, also where they are one. The step that answers such walls must let those through.
- Revisit: if callers want the second body's seam in the result; drop the marking in `touching_among`, in `crates/kernel/src/edge_contacts.rs`. The code change is small, but it changes the face and edge IDs of results once such walls are answered.

## Sources

- docs/plan.md, P5-39.
- ADR 0506, ADR 0516, ADR 0518, ADR 0520.
- `crates/kernel/src/arc_edges.rs` (`rim_in_wall`, `edge_in_face`), `crates/kernel/src/edge_contacts.rs` (`parts_nothing`, `touching_among`), `crates/kernel/src/face_groups.rs` (`check_sides`).
