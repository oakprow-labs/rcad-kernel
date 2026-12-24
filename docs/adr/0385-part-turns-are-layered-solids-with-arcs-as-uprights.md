# 385. Part turns are layered solids with arcs as uprights

Status: accepted, 2026-12-24.

## Context

P4-24 asks for revolved bodies: part turns, and solids on the axis. This is its first part: a profile that is clear of the axis, turned by less than a full turn, as a solid. docs/plan.md wants one routine for layered bodies (P4-21) and sets the boundaries: a full turn, one ulp less and one more, and an edge just under, at and just over the linear tolerance from the axis. It gives no public names and no error for a corner or a cap that comes too close. [PR 184](0184-revolved-splines-use-turn-spline-parameter.md) left ends between 1 and 100 times that tolerance from the axis to the body operations.

## Decision

- **A part turn goes through `build_layered`,** with the arcs of the corners as its uprights (`revolve_solid`).
- **What it shares with the extrusion is a private module,** `moved_profile.rs`: the caps, the rings with their uprights, and turning the stack the right way out.
- **It returns `LayeredBody` and `LayeredRole`,** and an arc is an `Upright`.
- **A corner that ends up less than the linear tolerance from where it started is refused** (`<`), with `RevolveError::CapsTooClose`. The distance is measured straight across, as vertices are compared, so one rule covers a very small turn and one just short of a full turn, such as one ulp less.
- **An edge is on the axis below the linear tolerance** (`<`), as docs/plan.md and `revolve_line` have it. For now that is `RevolveError::Side` with `ProfileOnAxis`. Between 1 and 100 times the tolerance a thin wall is built.
- **An edge with only one end on the axis is refused as that side too,** with `Geometry(ExtentBelowTolerance)` and the distance of that end. `revolve_line` looks at the radius of a wall's start alone, and rounding on a tilted axis is enough to put the two ends of an edge at the tolerance on either side of it. The side named is the wall that ends at the corner or, without one, the edge that starts there.
- **The profile as a whole is tested against the axis at its corners,** besides `revolve_line`'s test of each line, because two lines that both stop at the axis cross it without either one crossing.
- **A line whose `deviation` is the linear tolerance or more is `UnsupportedSide`,** the limit that the extrusion uses for its cylinders.
- **The `Cylinder` from `revolve_line` is made again with the height of its p-curve.** Away from the model's axes the two differ by rounding, and the geometric check refuses a p-curve one ulp outside its surface.
- **`RevolveError::Invalid` has a named field,** as `ExtrudeError::Invalid` does, so that the edge of the profile can be added later.
- **Only solids.** No task asks for a revolved sheet.

## Rejected

All are the author's own; no source gives them.

- A builder of its own for revolutions. It repeats the part that is easiest to get wrong, the reason docs/plan.md gives in P4-21 for one routine.
- Copying the shared steps from `extrude.rs`, or one public "move a profile" operation, a public name that no doc asks for.
- An enum of roles for revolutions, which would name the same parts again.
- For a turn that nearly closes: building the two caps on top of each other, which passes `validate_geometry` though the solid touches itself; taking the turn as a full one, which guesses what the caller meant; and measuring along the arc, which accepts ends that coincide.
- Refusing walls between 1 and 100 times the tolerance from the axis. The plan sets the boundary at the tolerance itself.
- For an edge with one end on the axis: `Construct`, which names no side; `ProfileOnAxis`, which says that the whole edge is on the axis; and moving the near end to the tolerance, which changes the caller's profile.
- Only the test of each line against the axis, without the one of the whole profile.
- Taking the plane or cylinder for a line that is off it by the tolerance or more, and leaving it to `validate_geometry`, whose error does not name the edge.
- A tuple variant for `Invalid`, which cannot gain a field without breaking callers.
- Widening the `Cylinder` by the linear tolerance, as `revolve_line` does its `Plane`. Every wall would be higher than it is.

## Consequences

- A full turn, an edge on the axis, holes, and other kinds of side are named errors until the rest of P4-24, P4-23, and P4-26 and P4-27. An edge on the axis can then be accepted without breaking a caller.
- **Found and not fixed:** far from the origin, a short line made from its corners is not within the angular tolerance of the axis, so its side is refused. The rule is P4-8's ([PR 185](0185-near-perpendicular-lines-revolve-to-planes.md)), and docs/enhancements.md has the measurements and options.
- **Also found and not fixed:** an edge along the axis that is shorter than the linear tolerance is refused, but one square to it is built, because `revolve_line` widens its `Plane`. docs/enhancements.md has the options.
- There is no revolved sheet; docs/enhancements.md has the options.

Revisit: the roles, when the full turn is built and before the first release; a seam would be a `RingEdge` and a circle an `Upright`. Not cheap after a release: callers that match on the roles break.

Revisit: `CapsTooClose`, if callers often compute a full turn as a sum that comes out an ulp short; the test is in `Turn::new`. Cheap: accepting more breaks no caller.

Revisit: the error for one end on the axis, when the rest of P4-24 gives such corners a single vertex; `Turn::check_corners`. Cheap: accepting more breaks no caller.

Revisit: the test of the whole profile, with P4-26, when sides may be curves; corners alone do not hold a curve. The change is in `Turn::new`.

Revisit: short edges square to the axis, before a release carries `revolve_solid`; a length check beside `Turn::sweep`. Not cheap after: refusing more breaks callers.

Revisit: `UnsupportedSide`, with P4-26 and P4-27, which build that side as a spline or a cone.

Revisit: the remade `Cylinder`, if `revolve_line` ever takes the height from the p-curve; `Turn::round`. Cheap.

## Sources

Lines are as of 39ecd28.

- docs/plan.md:1480-1492 (P4-24) and 1439-1459 (P4-21, one routine); docs/design.md:520-527 ("Exact where the type exists") and 213-223 (one change report).
- [PR 184](0184-revolved-splines-use-turn-spline-parameter.md): the range near the axis left to body operations, and a positive angle.
- [PR 185](0185-near-perpendicular-lines-revolve-to-planes.md): `deviation`, and the widened plane.
- [PR 363](0363-same-builder-steps-for-small-rings.md): a seam is an `Upright`.
- crates/construct/src/revolve.rs:430 (`revolve_line`) and 382 (its widened `Plane`); crates/kernel/src/revolve.rs:158 (`revolve_solid`), 257 (`Turn::new`), 329 (`Turn::check_corners`) and 396 (`Turn::round`); crates/kernel/src/moved_profile.rs:21 (`Motion`).
- Tests: crates/kernel/tests/revolve.rs (`lines_that_start_anywhere` for the remade cylinder) and crates/kernel/tests/revolve_boundaries.rs.
- No other kernel was consulted.

Edit (2026-12-24): PR #PRNUM builds the holes of extruded profiles only, which is what docs/plan.md asks of P4-23. A revolved profile with holes is still `RevolveError::Holes`, and docs/enhancements.md has what is left ("No revolved profile with holes").

Edit (2026-12-24): PR #PRNUM builds the spline sides of a full turn that has an edge on the axis, so `RevolveError::UnsupportedSide` is no longer returned for them. It is for a spline next to a `Cylinder`, by name of the spline, until P4-26a, and still for splines in part turns, for circles and for slanted lines. The test of the whole profile against the axis takes the control points of a spline as its corners.
