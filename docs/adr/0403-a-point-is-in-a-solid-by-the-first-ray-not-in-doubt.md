# 403. A point is in a solid by the first ray that is not in doubt

Status: accepted, 2026-12-25.

## Context

P5-27 asks whether a point is inside a solid, outside it or on it, by a ray and the faces it hits. A ray that passes within the tolerance of an edge, a vertex or a tangent is dropped for the next of a fixed list, and `BudgetExceeded` is the answer when the list runs out. The plan does not say which directions, how many, how long a ray is, what a face on another surface does, or what "inside" means for a body turned inside out. A valid p-curve may be up to its edge's tolerance from the edge. The caller is P5-28, for which a wrong side is far worse than an error.

## Decision

- **"On" is decided first,** by `locate_in_face` on every face whose box and carrier are near the point: a vertex before an edge before a face, and of two of a kind the one on the face with the lower ID. This is option 1 of the entry on rays that start on a face in docs/enhancements.md, which is removed.
- **Inside is an odd number of crossings.** Voids, several shells and holes need no rule of their own. A body turned inside out has the same inside, the space its faces enclose. `check_operands` refuses such a body, and until voids are modelled (V1) one with a void, so both answers are for a caller that skips it.
- **A face is bounded by its edges' curves.** `locate_in_face` places a point against the p-curves, so it halves the polyline next to the point until the point is clear of it. A p-curve then passes a point further than the edge's tolerance from the curve on the same side as the curve.
- **A ray as near a vertex as the p-curves of a face end from it is dropped,** if that is more than the vertex's tolerance: the step between two p-curves can cut off what is there.
- **Crossings in a row must go through the boundary in opposite ways.** If two go the same way, the ray is dropped.
- **There are 24 directions, in a fixed order.** Each is over 4 degrees from every direction with whole coordinates up to 3, and from every plane square to an axis or to a diagonal of two axes. They are at least 35 degrees apart, none is opposite to another or its image in a swap or a change of sign of the axes, and any half of the sphere holds at least 9. They come from a random search and are written as whole numbers.
- **A line is met with the whole plane or cylinder of a face,** wide enough that the line cannot leave it. The solver does not report a touch that is off the patch.
- **The line runs both ways, to twice the size of the box around the solid and the point plus 8192 tolerances.** An end of a line within the tolerance of a surface stands for the crossing nearby, so the ends are kept away from the box. Only crossings ahead of the point count. A point clear of the box is outside without a ray.
- **A crossing needs a slope of at least 8 tolerances over that length, and of 64 ulps of the largest coordinate over the tolerance** (`<` is dropped). The first keeps what an end stands for out of the box. The second keeps the crossing within an eighth of the tolerance, if heights are off by 8 ulps at most.
- **How near a ray comes to an edge is found by halving the edge,** with a bound on the curve's speed. A ray that 4096 pieces do not settle is dropped.
- **A face on another surface stops only the rays that reach its box.** The error names the first such face, and is given only if no other ray answers.
- **The function has an error type of its own,** `PointInSolidError`, private to the crate.

## Rejected

All are the author's own unless a source is named.

- The solid angle (docs/drafts/tracks.md, N1): an integral for each question. It is the oracle in the tests instead.
- New variants on the public `LocateError`. `locate_in_face` would never return them, and the name of the face and the end of the list belong to a solid.
- The parity alone, without the check of the ways. One missed crossing would turn the answer round.
- A second ray that must agree. P5-28 already asks about a second point of each group.
- Dropping a ray whose hit is within the tolerance plus the polyline's deviation of an edge (a review's suggestion). A point on the face there would still be called off it, and then given a side.
- A finer polyline everywhere. A rim of radius 12.7 would need many times the pieces for every question.
- All the images of one direction under swaps and signs of the axes. A symmetrical body can block them together.
- A line that starts at the point. Its start can be within the tolerance of a face's plane beside the face, and then stands for the crossing nearby.
- The patch of the face instead of the whole surface, for the touches it hides.
- An error at the first ray that reaches a face on another surface. Another ray may miss it.
- "Inside" as the side of the material for a body turned inside out. No result of an operation is such a body, and `validate_geometry` refuses one.
- Roots of a line with a plane and a cylinder worked out here. `intersect_curve_surface` has them, with their rules at the tolerance.

## Consequences

- `kernel` depends on `intersect`, as docs/design.md lays out.
- `locate_in_face` is more accurate beside a curved edge, and takes a few more halvings for a point near one.
- A solid with a cone, sphere, torus or spline face mostly gets `UnsupportedSurface` for a point in its box.
- A p-curve is known to be within its edge's tolerance only where `validate_geometry` samples it.
- Beside an edge whose p-curves are off it, "on" and "off" can differ from the face within about the tolerance: from 0.89 to about 1.12 tolerances in tries on perturbed prisms, with no side wrong.
- Beside a corner whose p-curves end far from the vertex, the answer is an error.
- Every question measures the boxes of all faces again.

Revisit: the surfaces a ray can be judged with, when the solver of their curves lands; `Carrier::of` in `locate_solid.rs`. Cheap: an error becomes an answer.

Revisit: the length of the list, if a real body blocks all 24; `DIRECTIONS`. Cheap: the function is private.

Revisit: the boxes measured for each question, when P5-28 asks about many points of one body; keep the `Solid` value. Cheap, for the same reason.

Revisit: the meaning of inside for a body turned inside out, before the function is made public (docs/drafts/tracks.md, N1). Not cheap after that.

## Sources

Lines are as of bd3fcc8.

- docs/plan.md, P5-27 and P5-28; docs/design.md, the list of crates (`kernel` over `intersect`); docs/drafts/tracks.md, N1.
- [PR 322](0322-curve-surface-intersection-is-one-function.md): what a curve and a surface give, and what an end stands for.
- [PR 335](0335-point-in-face-by-ray-parity.md), [PR 340](0340-spline-faces-reuse-point-in-face-rules.md) and [PR 365](0365-point-in-face-closes-pcurve-corner-gaps.md): a point in a face.
- [PR 354](0354-face-boxes-from-boundary-edges.md): the boxes of faces. [PR 380](0380-derivative-bounds-of-spline-curves.md): the bound on a spline's speed.
- [PR 397](0397-a-solid-is-the-right-way-out.md): a solid that is inside out is refused.
- crates/kernel/src/locate_solid.rs:95 (`DIRECTIONS`), 148 (`locate_in_solid`), 227 (`boundary_at`), 312 (`cast`), 348 (`crossings`), 394 (`least_slope`), 406 (`passes_near_boundary`), 462 (`Carrier`) and 515 (`passes_near`); crates/kernel/src/face_pairs.rs:78 (`is_reached_by`) and 169 (`extent_on_any_surface`); crates/kernel/src/locate.rs:216 (`uv_deviation`) and 362 (`Fineness`).
- Tests: crates/kernel/src/locate_solid/tests.rs and its folder; crates/kernel/tests/locate_curved.rs.
- No other kernel was consulted.

Edit (2026-12-27): PR #PRNUM. The boxes are no longer measured for each question. A boolean makes one `Solid` for each operand and asks it about both points of every group of faces of the other (`Solid::locate`). `locate_in_solid` is the same thing for one point alone, and only tests call it.
