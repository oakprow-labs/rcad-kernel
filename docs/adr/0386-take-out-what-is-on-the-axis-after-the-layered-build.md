# 386. Take out what is on the axis after the layered build

Status: accepted, 2026-12-24.

## Context

This is the second part of P4-24: profiles with an edge on the axis, by a part turn and by a full one. The first part turns a profile clear of the axis by less than a full turn, through `build_layered`, and gives every edge of the profile a side and every corner an arc. An edge on the axis has neither. docs/plan.md says what is left of it: one edge that the two caps share on a part turn, and nothing on a full one, where a flat end that reaches the axis is a disc with one edge, no seam and no marker. It also refuses a full turn of a profile that meets the axis at one point. It does not say how to build these solids, and gives no names for the errors.

## Decision

- **The axis is taken out afterwards.** A turn is built as the ordinary stack of `build_layered`, with a stand-in face for each edge on the axis. Euler steps then merge that face into the end cap, and join the vertices and edges that are in one place.
- **An edge on the axis is put on the axis itself.** An edge is on the axis if both its ends are less than the linear tolerance from it (`<`). The solid has that edge, and the ends of the lines that meet it, exactly on the axis.
- **The planes of the caps are wider than the profile by two linear tolerances:** one for the move to the axis and one for rounding. With one, a p-curve ends about 3e-14 mm outside for a 300 mm wide rectangle on a shifted axis. An extrusion makes its caps with the same code, so its planes are wider too.
- **A line along the axis with only one end on it stays refused.**
- **A full turn is a stack along the axis.** Each ring is the one circle of a corner, each layer is a side with its seam, and the first and last sides are the caps, which are discs. A flat side between two rings loses its seam with the operator that kills an edge and makes a hole loop (`kill_edge_make_hole`).
- **Two shapes are refused by name on a full turn.** `TouchesAxis` is a profile that meets the axis at one point, where the solid would meet itself. `Cavity` is one that leaves the axis more than once, which needs a second shell.
- **`ClearOfAxis` replaces `FullTurn`,** the first part's error for every full turn. Only a profile clear of the axis is still refused, which makes a ring. P4-25 deletes the variant if no release has carried it. Otherwise it stays defined and is no longer returned.
- **The change report names a full turn as it does a part turn.** The roles are those of the start of a part turn: sides, uprights (the circles), and ring edges (the seams) and vertices in ring 0. The request index is the position of the profile's edge.

## Rejected

All are the author's own; no source gives them.

- A second builder that knows about the axis. It would repeat the ring and layer code for a few steps that the operators already have.
- Leaving an edge near the axis, and the ends of its neighbours, where the profile has them. The start and the end of the turn could then be up to twice the tolerance apart at a vertex they share.
- Taking a line with one end on the axis as on it. Its other end would move by the tolerance or more, and the body would no longer be within the tolerance of the profile.
- A routine of its own for full turns.
- One general error for `TouchesAxis` and `Cavity`. The caller could not tell a shape that can never be built from one that is not built yet.
- Keeping the name `FullTurn`, which says that no full turn works.
- The roles of the stack that is built, for a full turn. They would number layers along the axis, which the caller never gave.

## Consequences

- A rectangle with a side on the axis, turned all the way, gives the test cylinder.
- Two points that the first part left open are settled: the roles of its report stay for full turns, and a line with one end on the axis stays an error.
- Within rounding of the linear tolerance from the axis, rounding decides whether an edge is on it. The result is a valid solid or a named error (docs/enhancements.md).
- A full turn that encloses a cavity is not built; docs/enhancements.md has the options.

Revisit: a line with one end on the axis, if callers meet it with real profiles; a second limit in `Turn::ends_on_axis`, and a stored tolerance on the vertices moved. Cheap: accepting more breaks no caller.

Revisit: `Cavity`, once booleans can leave a cavity or `build_layered` can add a shell to a body; the check is in `Turn::edges_off_axis`. Cheap: accepting more breaks no caller.

Revisit: `ClearOfAxis`, with P4-25, which builds rings; the same function.

Revisit: the roles of a full turn, before the first release that carries them; `finish_full_turn` in `on_axis.rs`. Not cheap after: callers that match on the roles break.

## Sources

Lines are as of 006edb3.

- docs/plan.md:1439-1459 (P4-21, one routine), 1480-1492 (P4-24) and 1494-1499 (P4-25); docs/design.md:520-527 ("Exact where the type exists") and 213-223 (one change report); docs/drafts/phase-5.md:595-597 (P5-48, cavities).
- [PR 184](0184-revolved-splines-use-turn-spline-parameter.md): ends near the axis are left to the body operations.
- [PR 185](0185-near-perpendicular-lines-revolve-to-planes.md): the widened plane, and a cylinder that keeps the axis as `z`.
- crates/topology/src/euler.rs:197 (`kill_edge_vertex`), 337 (`kill_edge_face`) and 399 (`kill_edge_make_hole`); crates/topology/src/split.rs:171 (`join_edges_kill_vertex`).
- crates/kernel/src/revolve.rs:200 (`revolve_solid`), 386 (`Turn::ends_on_axis`), 398 (`Turn::edges_off_axis`), 496 (`Turn::drawn_to_axis`) and 593 (`Turn::stack`); crates/kernel/src/on_axis.rs:20 (`share_still_edges`) and 64 (`finish_full_turn`); crates/kernel/src/moved_profile.rs:167 (`cap`).
- Tests: crates/kernel/tests/revolve_on_axis.rs and crates/kernel/tests/revolve_boundaries.rs (`rounding_beside_the_axis_leaves_no_plane` for the wider planes).
- No other kernel was consulted.

Edit (2026-12-24): PR #PRNUM builds the full turn of a profile clear of the axis, so `RevolveError::ClearOfAxis` is no longer returned. It stays defined, though no release has carried it and this file says that P4-25 deletes it: names in the public API are only added for now, and `ExtrudeError::Holes` was kept in the same way.

Edit (2026-12-24): PR #PRNUM lets the first and the last side of a full turn's stack be splines that reach the axis. Such a side is a cap of the stack like a disc, and then gets its seam, its pole and its marker, in `poles.rs`. A spline is on the axis only if all its control points are less than the linear tolerance from it, since it can leave the axis between its ends. A corner after a spline is on the axis only if the spline ends less than the tolerance from it, as well as the next edge starting there. After a line only the start of the next edge counts, as before (docs/enhancements.md, "The end of a line can be moved to the axis from farther off than the tolerance").
