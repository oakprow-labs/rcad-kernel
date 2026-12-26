# 429. A cut within the tolerance of an edge's end is that end, and the pieces name the edge as their parent

Status: accepted, 2026-12-26.

## Context

P5-24 cuts the edges of each operand of a boolean at the vertices of P5-22. The plan asks that a cut at an existing vertex does nothing, and leaves open when a cut is at one, where the result goes and how a piece is traced.

## Decision

- The cuts are made on a copy of the operand (`Body::duplicate`), one edge at a time in ID order, up the curve. The order the new vertices are given in does not matter: of two at one parameter and position, the one with the larger stored tolerance comes first.
- A cut is at an end of its edge, or of the piece left to cut, when its position is strictly (`<`) within the tolerance of that vertex, at the larger of the session's and the two stored ones, as `validate()` has two vertices. Exactly at the tolerance the edge is cut.
- The stretch between the end and the parameter must stay at the vertex too, else `ThroughEnd`.
- A new vertex has at most one vertex on each operand, else `SecondVertex`. A curve that is not at the position at its parameter is `OffEdge`.
- Each piece names the operand's edge as its one parent. The vertex made in the body takes the tolerance stored on the `NewVertex`, and the pieces keep the edge's.
- Where a new vertex is at one the operand already had, that vertex keeps its own position and tolerance, not those of the `NewVertex`. A later step that needs the joined values reads them from the `NewVertex`.
- The markers of collapsed sides at the ends of the edge are taken off before the split and put back on the halfedges that start where the old ones did.
- The errors are the crate's own, and no name is public.

## Rejected

- Cutting the operand in place and undoing on failure: `split_edge_make_vertex` removes the old edge, so it cannot be restored with its ID. The author's own.
- Counting a cut exactly at the tolerance as the end (`<=`): `validate()` takes two vertices that far apart as two. The author's own.
- Telling an end by the parameter alone: the parameter's scale differs between curves, and the tolerance is a distance. The author's own.
- A map from pieces to edges beside the body: the body already stores parents. The author's own.
- Refusing every edge with a pole at an end with `CornerHasMarker`: every seam of a ball ends at one. The author's own.
- Running `validate_geometry` after the cuts: the body is cut again by the face splits. The author's own.

## Consequences

- A refused call leaves the operand as it was, but the IDs it took from the shared source are not given back (ADR 0301).
- Two cuts within the tolerance of each other make one vertex, the one of the lower parameter. An edge that stores a larger tolerance than its end vertices can refuse a cut beside an end (both in docs/enhancements.md).
- Whoever wires the public boolean maps these errors to a `BooleanFault`.

Revisit: if a later step needs the history before the body, return the pieces from `split_edges` in crates/kernel/src/split_edges.rs. Cheap to reverse: nothing is public or saved in a new form.

## Sources

- docs/plan.md, P5-3, P5-5, P5-22 and P5-24.
- docs/adr/0301-split-and-join-make-new-edges.md, 0311-part-of-a-curve-method-is-named-restricted.md, 0405-new-vertices-join-by-validates-rule.md and 0410-new-vertices-where-edges-meet-faces.md.
- crates/topology/src/split.rs (`split_edge_make_vertex`), crates/topology/src/two_bodies.rs (`duplicate`) and crates/topology/src/geometric.rs (`check_vertex_ends`).
