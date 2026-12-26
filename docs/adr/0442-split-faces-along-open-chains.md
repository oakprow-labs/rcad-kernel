# 442. An arc goes into the corner that its direction is in, and each arc is one edge for both bodies

Status: accepted, 2026-12-26.

## Context

P5-25 splits faces along arcs that start and end on their boundaries, one by one with MEV and MEF. The plan gives the rule for a vertex with several corners: exact for lines, tolerant for curves, a tie is `TangentContact`. Open here: what the tolerance is measured on, how an arc becomes an edge on a cylinder with a seam, what to do with ends that are off their vertex or their patch, and what a failed split leaves.

## Decision

- An arc goes into the corner whose face part, anticlockwise from the edge that leaves the vertex to the one that arrives, holds its direction. For a face whose surface normal points into the solid the two are swapped. Exactly one corner must hold it, else `NoCorner`.
- Between two straight p-curves the order is the exact sign of `orient2d` on the stored velocities. Otherwise both directions are tangents of the 3D curves in the plane that touches the surface, and they are one direction if the angle between them is less than the angular tolerance (`<`), as `Tolerance::is_parallel` has it. Exactly at the tolerance they are two.
- Two edges at a corner that leave in one direction are a tie as well, unless they are the one edge that ends there.
- Each arc is made into one edge first (`arc_edges`), with one curve and a p-curve on each face, all on exactly the same range. A circle or an ellipse that an arc runs past the start of is given the longer range, and its fitted p-curve is joined there, a turn on.
- A p-curve on a cylinder is put on the turn whose middle is nearest that of the surface's domain.
- An end outside a surface's domain is drawn in by the least that brings it inside, strictly less than the tolerance in space, else `OffPatch`.
- An edge stores the tolerance it needs to reach its vertices and, in (u, v), the edges on either side of it. Over the growth limit is `ToleranceExceeded`.
- An arc that ends at a new vertex inside the face, and whose curve runs towards the boundary, is made in three steps: MEV against its curve, MEF beside it, and KEF of the first edge.
- The faces are split on a copy of the operand. Both pieces get new IDs and name the old face as their one parent. Every arc must have a different piece on each side at the end, else `LooseChain`.
- A face with holes, arcs that do not reach the boundary, and one arc from a corner to itself are typed errors for now.
- Nothing is public.

## Rejected

- Measuring the angular tolerance in (u, v): `u` can be an angle and `v` a length, so an angle there has no fixed meaning (crates/geometry/src/parameter_space.rs).
- Taking a curve's direction from its fitted p-curve: a fit is only within the linear tolerance, so its tangent is much farther off than the angular one. The author's own.
- An angular tolerance for two lines as well: docs/plan.md, P5-25 asks for an exact answer.
- Telling the two sides of a seam apart by their place in (u, v): the directions already do. The author's own.
- Splitting an arc in two where its closed curve starts: one arc is one object (docs/plan.md, P5-23).
- Moving the control points of a fitted p-curve into the domain: it changes the curve's shape. The author's own.
- Reversing the curve of an arc that runs towards the boundary: both bodies share it. The author's own.
- Leaving the holes of a split face on the piece that keeps its handle: it can be the wrong piece without an error. The author's own.
- Running `validate` here: the body is split again by P5-26, and P5-30 checks the result. The author's own.

## Consequences

- The areas of the pieces add up to the face's up to rounding for exact p-curves, and for fitted ones to within about the tolerance times the length of the arcs.
- Until part 2 and P5-26, a pair is refused wherever a face has holes or a closed curve inside it, for example a drum through a box.
- A refused split leaves the operand as it was, but the IDs it took are not given back (ADR 0301).
- The new edges do not name the two faces that made them: P5-29 records that.
- Limits: docs/enhancements.md, "Split faces: what is refused, and what is only checked at the ends of an arc".

Revisit: if touching curves with different bends have to be told apart (P5-41); compare curvatures in `crates/kernel/src/split_faces/corner.rs`. Cheap, nothing is public or saved.

Revisit: when curves of two cylinders are fitted (P5-15); let `run_on` in `crates/kernel/src/arc_edges.rs` join splines in space too. A few lines.

## Sources

- docs/plan.md, P5-23, P5-25, P5-26, P5-29 and P5-30.
- docs/design.md, "Boolean operations" and "Identity through an operation".
- docs/adr/0301, 0303, 0313, 0405, 0406, 0410, 0417, 0429 and 0432.
- crates/topology/src/euler.rs (`make_edge_vertex`, `make_edge_face`, `kill_edge_face`), crates/topology/src/geometric.rs (`check_vertex_ends`, `check_corner`), crates/numeric/src/orientation.rs (`orient2d`), crates/nurbs/src/join.rs.
- The Euler operators are after Mäntylä, An Introduction to Solid Modeling (1988), as crates/topology/src/euler.rs cites it.
- No other kernel's code was read.

Edit (2026-12-26): PR #443 is the second part. A face with holes is no longer refused as such, only one that falls apart with a hole that no chain joins to the loop that is split. Arcs that split nothing are now added before those that do, and `LooseChain` also covers a single chain between two loops. One arc from a corner to itself stays an error until P5-26.

Edit (2026-12-26): PR #PRNUM splits faces along curves that do not reach the boundary, and along one arc from a corner to itself. `ClosedAtCorner` is left for an arc whose two ends leave in one direction.
