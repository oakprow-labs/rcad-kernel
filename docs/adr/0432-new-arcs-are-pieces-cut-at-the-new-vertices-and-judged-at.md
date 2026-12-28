# 432. New arcs are pieces cut at the new vertices and judged at their midpoints

Status: accepted, 2026-12-26.

## Context

P5-23 asks for each face pair's surfaces to be intersected, each curve cut at the vertices of P5-22, and the arcs with their midpoint inside both faces kept. Open here: which vertices cut a curve, what is too short to be an arc, how loose an arc may have to be, what to do with the stubs a patch leaves past its face, and what to do with contacts and faults.

## Decision

- A vertex cuts a curve of two faces if it lists both faces and is strictly within its own tolerance, or the stored tolerance of an edge it is on, of the curve.
- A piece shorter than the tolerance (`<`) is no arc; one exactly as long is. This is the rule of `intersect_surfaces` for isolated points.
- A piece is dropped if its midpoint is outside either face and kept if inside both.
- A patch may reach past its face (an extruded cap by twice the tolerance), so an open curve runs on past the last vertex. A piece with an end that has no vertex, and its midpoint on a boundary and outside neither face, is dropped unless one of nine places along it, its ends among them, is inside both faces. Any other piece with its midpoint so is an internal fault.
- A kept piece of an open curve needs a vertex at both ends. A closed curve with no vertex is one arc with no ends; with one vertex, one arc from it to itself. An arc across the start of a closed curve runs past the end of its domain.
- The curves where two boundaries meet close up, so a vertex where an odd number of arcs end is an internal fault. A piece between two vertices that is too short to be an arc counts at both.
- An arc names the tolerance its edge must store where a vertex is only within an edge's tolerance of it (ADR 0410), the larger of its two ends'.
- A touching curve with a piece not outside either face is `TangentContact`; a crossing point not outside either face is `SingularIntersection`; an isolated point is not judged.
- Faces on one surface make no arcs: P5-22 has refused an edge that lies in a face, so they do not overlap.
- A pair that `intersect_surfaces` does not solve, or not within the tolerance, is an internal error that names both faces.
- Nothing is public.

## Rejected

- Every vertex near the curve, whatever faces it lists: a vertex of other faces would cut it. The author's own.
- Cutting at any distance up to the growth limit: it can put a vertex of one line of a shallow cut on the other. The author's own.
- Dropping a kept piece that has an end with no vertex: docs/plan.md, P5-23.
- Calling every midpoint on a boundary a fault: it refuses bodies from `extrude_solid`, whose caps overhang. The author's own.
- Dropping every such stub without looking along it: an arc with a lost end can have its midpoint on the edge of a hole. The author's own.
- Judging every arc at several points: it costs a walk of both boundaries for each and still does not find every lost vertex. The author's own.
- Splitting an arc at the start of its curve into two: one arc is one object (docs/plan.md, P5-23).
- Recovering the crossings that P5-22 loses (ADR 0410) in this step: they have to come from `intersect` with the point. The author's own.

## Consequences

- A lost vertex is found where a piece it leaves is inside both faces at its midpoint, or an odd number of arcs ends at another vertex. Otherwise it is not (docs/enhancements.md, "New arcs").
- Where surfaces cross at an angle other than a right one, a vertex within the tolerance of both can be farther from their curve. Valid bodies are then refused, at any slope (same entry).
- Two cylinders that are not solved are refused when their face boxes overlap, although the faces may not meet.

Revisit: if lost vertices give wrong bodies; give the crossings from `crates/intersect/src/curve_surface.rs` and take them in `crates/kernel/src/new_vertices.rs`. Cheap, nothing is public or saved.

Revisit: if the refusals near a vertex matter; let a vertex within the tolerance of both surfaces cut its curve in `crates/kernel/src/new_arcs.rs` and store the distance on the arc. It needs a rule for the two close lines of a shallow cut.

Revisit: when the public boolean is wired; map the unsolved pair to a `BooleanFault`, which needs a variant of its own or a looser reading of `UnsupportedSurface`. A new variant is a public name.

## Sources

- docs/plan.md, P5-22 and P5-23.
- docs/design.md, "Boolean operations" and "Tolerance model".
- docs/adr/0405, 0410, 0416, 0417 and 0418; docs/enhancements.md.
- crates/kernel/src/new_arcs.rs.
- No other kernel's code was read.

Edit (2026-12-27): PR #465 makes the boolean public. The unsolved pair of faces is now `BooleanFault::UnsupportedPair`, a variant of its own, in `kernel::boolean`.

Edit (2026-12-28): PR #PRNUM records that the refusals of a shallow crossing are not only near a vertex. They happen too at a plain crossing far from every vertex of the operands, where two walls cross at a small angle, so the second Revisit applies there as well. The measured case and the options are in docs/enhancements.md, "New arcs".
