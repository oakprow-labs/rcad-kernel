# 410. A new vertex covers every edge that it cuts, and edges that pass within the tolerance make one

Status: accepted, 2026-12-25.

## Context

Part 2 of P5-22 (docs/plan.md:1839) finds where the edges of each operand meet the faces of the other and gives the points to the joining of ADR 0405. Open here: which contacts are refused and with which fault, when the end of an edge that stops on a face is a touch, what a vertex must cover when it lands on an edge of a face, and what to do where two bodies come within the tolerance though no edge meets a face there. The last happens at sharp edges: where the faces beside a gap `g` meet at an angle `a`, an edge of one body crosses the neighbouring face of the other `g / sin a` from the edge it passes, so faces less than the tolerance apart were taken as not touching. The search for where edges pass also asks for the nearest point of an edge from many points of another, some of them with two places of an ellipse exactly as near, which was an error.

## Decision

- An edge is met with the faces that `faces_that_can_meet` pairs with a face it bounds, at the session tolerance widened by the edge's stored one.
- Where an edge passes strictly within the tolerance of an edge of such a face, widened by both stored ones, a point is made at the nearest approach, on both edges. It is left out where a crossing of the two edges, found from either, on the other edge or on a vertex at its end, is within 100 times that widened tolerance of it.
- A point inside or on a face that is marked tangent is `TangentContact`. An end of an edge can be marked so where the edge only stops, so an end counts only if the cosine of the angle between the tangent and the normal is at most 1/100 (`<=`): the tolerance over the length of the guard band.
- An edge that lies in the surface of a face and reaches the face, at an end, at a crossing that is not outside, or by passing an edge of it, is `EdgeOnFace`, also where two faces on one surface overlap.
- Where a point is on an edge of the face, the vertex lists that edge at its nearest parameter and covers the curve there at that edge's tolerance.
- A vertex is reported if an edge meets a face or passes an edge there, or if it has old vertices of both operands. What it is on is listed in operand and then ID order. The parameter of an edge that ends there is the end's, else the least of its own points.
- These contacts are refused before the guard band is judged.
- Where two places of an elliptic edge are as near a point, either serves, as the start of a circle does at its centre: only the distance and one foot are used. This holds in `locate_in_face` and `locate_in_solid` too.
- No new `BooleanFault` variant.

## Rejected

- `CoincidentFaces` from this step: it needs the overlap test of two faces that P5-38 writes. The author's own.
- Every tangent mark is a touch: an end that only stops on a surface is marked so (crates/intersect/src/curve_surface.rs:136).
- Every end judged by its slope, whatever its mark: a closed edge that crosses at a shallow slope at its seam would be refused because of where the seam is. The author's own.
- Leaving the point on the face's edge to the split (P5-24): the piece would end farther from the vertex than its tolerance, which the geometric check refuses (crates/topology/src/geometric.rs:344).
- Meeting an edge at the tolerance of its end vertices too: it widens the tangent judgement along the whole edge. The author's own.
- A new fault variant for these contacts: the existing ones say what happened. The author's own.
- Finding a passing edge only through its crossings of the neighbouring faces: at a sharp edge they are farther from it than the tolerance. The author's own.
- Meeting each edge with a surface set up through each edge of the face: an ellipse or a spline edge has no such plane or cylinder to use, and it would help only an edge that lies in the face. The author's own.
- Leaving passing edges to P5-36: until then two faces less than the tolerance apart would be accepted as apart. The author's own.
- A point for every pass, whatever the crossings found: one contact becomes two vertices inside the guard band. The author's own.
- Finding here the crossing that a point off the face takes with it, or refusing the contact: `intersect_curve_surface` gives one point for a stretch (crates/intersect/src/curve_surface.rs:136), so the crossings have to come with it first, and the result holds within the tolerance without them. The author's own.
- Keeping the error for two places of an ellipse as near, or turning it into a fault: the two bodies cross cleanly, and the point that raised it can be millimetres from the edge. The author's own.
- Leaving such a point out of the search for passing edges: it would not cure `locate_in_face`. The author's own.
- Asking for the foot from just beside the plane of symmetry: rounding can cancel so small a step, and near the end of the stretch the foot moves far for it. The author's own.
- `Ellipse::nearest_point` picking one of the two: a caller of `geometry` would not see the jump (ADR 0258).

## Consequences

- A vertex may be farther from a face that it lists than its own tolerance, by up to the tolerance of the edge that found it. P5-23 must loosen its arcs to match.
- For an end exactly on a surface at a slope under 1/100, rounding decides between a vertex and `TangentContact`.
- A near miss at the tolerance or more that gives no point is accepted: an edge passing a face or an edge within the guard band, or two cylinders side by side. Under the tolerance it gives a point or a fault, except for a second pass of the same two edges within the guard band of their crossing, for two places that the sampled search cannot tell apart, and for a crossing that a point off the face stands for. Of the P5-20 corpus, stacked cubes 2 to 100 tolerances apart are refused by the guard band and cylinders side by side in the band are not. At exactly one tolerance, a turned copy may get another refusal, a vertex, or neither: the intersector can give an end in place of a crossing, and `locate_in_face` then finds that end outside.
- Two faces that touch away from every edge are not looked for here: P5-23 meets the surfaces.
- A vertex that only its stored tolerance puts on a face or an edge gives no point.
- A crossing inside a face is missing where the point of its stretch is off the face. The vertex is where the edge passes the face's boundary, on the same stretch. P5-23 takes an arc end with no vertex for an internal fault, and has to allow for this one or have the crossings from `intersect` (docs/enhancements.md).
- The search for where two edges pass works on parts of a curve, at least 64 to a turn. Of two places closer together than about two and a quarter parts, it can find only one.
- Two edges that cross less than the tolerance apart can still be refused, where their crossings with each other's faces are more than the tolerance apart.
- At a dip of exactly the tolerance the intersector can give no point for a circle that crosses a plane (docs/enhancements.md), and this step then accepts it.
- A spline edge with no single nearest point after six halvings, as at the centre of a spline circle, is still an error, here as in `locate_in_face`.
- A failure of the intersector stays an error of the crate's own. Whoever wires the public boolean must map it to a `BooleanFault`, and none fits an edge of a curve it does not take.
- Revisit: when P5-36 writes curve with curve, replace `passes` in crates/kernel/src/new_vertices/approach.rs with it; when P5-23 needs the lost crossings, give them with the point in crates/intersect/src/curve_surface.rs and take them in `meet`; when P5-37, P5-38 and P5-41 lift `EdgeOnFace`, `CoincidentFaces` and `TangentContact`, change `meet`, `passing`, `touches` and `check_lying` in crates/kernel/src/new_vertices.rs; if a step comes to need both places of an ellipse, return them from `either_foot` in crates/kernel/src/locate.rs. Cheap to reverse: nothing public is named or saved.

## Sources

- docs/plan.md:1839 (P5-22); docs/design.md:170 (guard band) and docs/design.md:675 (boolean operations).
- crates/intersect/src/curve_surface.rs:136 (ends), :199 (`intersect_curve_surface`) and :368 (`finish`).
- crates/topology/src/geometric.rs:344 (`check_vertex_ends`).
- crates/kernel/src/new_vertices.rs:170 (`runs_along`), :181 (`meet`), :250 (`passing`), :291 (`crossed`), :314 (`touches`), :331 (`check_lying`), :376 (`hit_node`); crates/kernel/src/new_vertices/approach.rs:27 (`passes`).
- crates/kernel/src/locate.rs:337 (`parameter_on`) and :381 (`either_foot`).
- docs/adr/0405-new-vertices-join-by-validates-rule.md; docs/adr/0258-nearest-point-as-inherent-methods.md; docs/adr/0340-spline-faces-reuse-point-in-face-rules.md; docs/enhancements.md, "New vertices: what is refused more than need be, or not looked for".

Edit (2026-12-26): PR #432 takes the arcs from these vertices. A lost crossing is not recovered: it is an internal error where the piece it leaves is inside both faces or an odd number of arcs then ends at a vertex, and is otherwise not found. An arc names the looser tolerance that its edge must store.

Edit (2026-12-27): PR #465 makes the boolean public. An edge and a face whose kinds the intersector is not solved for are now `NewVertexError::UnsupportedPair`, with both names, which `kernel::boolean` tells as `BooleanFault::UnsupportedPair`. A fault of the step that already had a `BooleanFault` keeps it, clashing numbers of unrelated ID sources are `UnrelatedIdSources`, and its other errors are told as `Unsolved`.

Edit (2026-12-31): PR #PRNUM. A circle or ellipse edge that lies in a flat face and runs along it is no longer `EdgeOnFace` on that account: it is judged as a contact.
