# 400. Close a full turn into a ring after the layered build

Status: accepted, 2026-12-24.

## Context

P4-25 is a full turn of a profile clear of the axis, which has genus 1. P4-24 builds a full turn as a stack of rings along the axis whose first and last sides are discs. A ring has no first or last side. `build_layered` makes solids of genus 0, or with the tunnels of PR 395 through both caps, and P4-20 has the operator that joins two faces of one shell through a handle. The plan also asks for a profile of one closed spline, although sides of spline type are P4-26.

## Decision

- **A ring is closed after the layered build.** The stack starts and ends on the same side of the profile, so its two caps lie on one surface. `kill_face_make_handle` makes one face of them, and `make_edge_kill_hole` adds the seam between their circles. The seams of flat sides are then taken out as for every full turn (ADR 386).
- **One closed spline that is the whole outer loop is built, by a full turn only.** It is what the plan's oracle needs. Any other spline or circle in a profile is still `UnsupportedSide`.
- **The circle of a spline profile is a spline too,** `NurbsCurve::from_circle`, whose parameter is that of the revolved surface. Every p-curve is then an exact line and nothing is fitted. Beside planes and cylinders the circles stay `Circle`s.
- **A spline is tested against the axis by its control points.** One less than the linear tolerance from the axis (`<`), in the profile's plane, is refused with `RevolveError::Side` and `ExtentBelowTolerance`. One at the tolerance or more past the axis (`<=` minus the tolerance) is `ProfileCrossesAxis`. The control points also count in the tests for a profile on the axis and out of its plane. A closed spline whose own corner is on the axis is `TouchesAxis`.
- **`RevolveError::ClearOfAxis` stays defined and is no longer returned.** This changes what ADR 386 planned.
- **A full turn of a profile with holes stays `RevolveError::Holes`.** Each hole would be a cavity in the shape of a ring, which is a second shell of genus 1.

## Rejected

The author's own, unless a source is given.

- A closed stack as a mode of `build_layered`. Every caller of the builder would carry a case that only a full turn has.
- A builder of its own for rings. It would repeat the ring and layer code for two operators that exist.
- Always starting the ring at a flat side. A ring of cylinders and splines need not have one, and the result is the same solid.
- Deleting `ClearOfAxis`. ADR 386 planned it for the case that no release had carried the name. Public names are only added for now, and `ExtrudeError::Holes` was kept in the same way.
- The least distance of the curve itself from the axis, by subdividing the spline. It would accept a few more curves, at the cost of a search with its own tolerance.
- Keeping the circle a `Circle` and fitting its p-curve on the spline side. docs/plan.md gives that to P4-26a, for a spline side next to a cylinder. A ring of one spline has no such neighbour.
- Building the holes of a full turn now. `build_layered` starts a new body each time and cannot add a shell to one.

## Consequences

- A washer has two planes and two cylinders, with V=4, E=6, F=4, L=6, and one closed spline has V=1, E=2, F=1.
- A curve that is clear of the axis is refused if a control point is not (docs/enhancements.md, "Revolutions: a control polygon past the axis").
- Far from the origin, `Profile::new` can cut a smooth closed spline at breaks that rounding makes look like creases. The profile then has more than one edge and is refused. A larger crease angle avoids it (docs/usage.md).
- The independent measure of area in the test crate does not finish in its 60 s on a revolved spline. The tests of spline rings check area against an integral along the profile, and saving and loading them compares no area.

Revisit: the test of the control points, if a caller meets it with a real profile, or with P4-26, when sides of spline type reach the axis; `Turn::check_clear` and `Turn::new`. Cheap: accepting more breaks no caller.

Revisit: circles as splines for the whole turn, with P4-26, where spline sides meet planes; `Turn::by_spline` would become a choice for each corner. Cheap before a release: it changes only which curve an edge has.

Revisit: holes on a full turn, once a body can have a cavity; docs/enhancements.md has the options under "No revolved profile with holes". Cheap: accepting more breaks no caller.

Revisit: `ClearOfAxis`, when the public errors are settled for 1.0. Removing it after a release has carried it breaks callers that name it.

## Sources

Lines are as of 62423fd.

- docs/plan.md:1423-1436 (P4-20), 1480-1492 (P4-24), 1494-1499 (P4-25), 1501-1513 (P4-26) and 1515-1529 (P4-26a); docs/design.md:520 ("Exact where the type exists") and 265 (manifold only).
- [PR 184](0184-revolved-splines-use-turn-spline-parameter.md): the parameter round the axis is the turn spline's own.
- [PR 385](0385-part-turns-are-layered-solids-with-arcs-as-uprights.md): the test of the whole profile against the axis at its corners, to be looked at again for curved sides.
- [PR 386](0386-take-out-what-is-on-the-axis-after-the-layered-build.md): a full turn as a stack along the axis, and the plan for `ClearOfAxis`.
- [PR 395](0395-holes-are-tubes-opened-into-the-end-cap.md): the tunnels of extruded holes.
- crates/topology/src/genus.rs:53 (`kill_face_make_handle`, Mäntylä's KFMRH, Mäntylä 1988) and crates/topology/src/euler.rs:442 (`make_edge_kill_hole`).
- crates/construct/src/revolve.rs:272 (`revolve_spline`); crates/nurbs/src/analytic.rs:69 (`NurbsCurve::from_circle`).
- crates/kernel/src/ring.rs:14 (`close_to_ring`); crates/kernel/src/revolve.rs:215 (`revolve_solid`), 284 (`edges`), 440 (`Turn::edges_off_axis`), 501 (`Turn::check_clear`), 657 (`Turn::spline`) and 693 (`Turn::stack`); crates/kernel/src/on_axis.rs:67 (`finish_full_turn`).
- Tests: crates/kernel/tests/revolve_ring.rs and crates/kernel/tests/revolve_ring_boundaries.rs.
- No other kernel was consulted.
