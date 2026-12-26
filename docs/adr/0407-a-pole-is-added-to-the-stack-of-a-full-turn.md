# 407. A pole is added to the stack of a full turn

Status: accepted, 2026-12-25.

## Context

P4-26 asks for revolved bodies with spline sides, next to one another or to a `Plane`, and for poles where such a side meets the axis. docs/plan.md says that the circles between the sides are spline edges, so that nothing is fitted, and that a spline side next to a surface that uses the angle is a named error until P4-26a. It does not name the error, or say what happens to a side that comes near the axis between its ends. This is the first part of the task: a full turn of a profile that has an edge on the axis.

## Decision

- **A pole is made after the stack.** The first and the last side of a full turn are caps of the stack that `build_layered` makes, as a disc is. A spline side that reaches the axis then gets its seam and its pole from the Euler operators, and a `CollapsedSideMarker` on the halfedge that starts at the pole (`poles.rs`). A side with a pole at each end has no circle, so there is no stack, and it is built directly.
- **The circle at the end of a spline side has the side's own parameter.** It is `NurbsCurve::from_circle` over the full turn, whose knots and weights are those that `revolve_spline` gives its surface. So the circle's parameter is `u` on the spline sides beside it. On a `Plane` its p-curve is the circle's control points in the plane's axes, with the same knots and weights. A corner with no spline beside it keeps a `Circle` with the angle.
- **An end less than the linear tolerance from the axis is a pole** (`<`), and is put on the axis itself. The control points next to it that are as near go with it. There can be at most one fewer of them than the spline's degree, so with the end they are at most as many as the degree.
- **At a pole, a spline that ends there and the edge that starts there both have to be that near.** They can meet across a gap, and more so if the profile was made with a looser tolerance than it is turned with. If the spline ends, or the next edge starts, the tolerance or more from the axis, the corner is not on the axis, nothing is moved, and a full turn is `RevolveError::TouchesAxis`, `RevolveError::Side` if the edge on the axis is in two pieces and its other end is on the axis, or `RevolveError::UnsupportedSide` if it is in one piece and neither end is on the axis then. Where a spline starts at a pole, the line before it is not judged: it can end that far off, as the consequences say.
- **Every other control point has to be the linear tolerance or more from the axis,** in the profile's plane. If not, the side is refused with `RevolveError::Side`, `Geometry(ExtentBelowTolerance)` and the distance. This covers a side that touches the axis at its middle, and one that runs along it for a whole piece. At the tolerance the side is built, with a neck that thin.
- **A spline side next to a `Cylinder` is `RevolveError::UnsupportedSide`,** which exists already, with the position of the spline.
- **A spline is on the axis only if all its control points are.** It then sweeps nothing, as a line there does, and is judged at the same stage: its length on the axis is checked after the sides.
- **Which circle of a flat side is the hole is judged from the line's own ends,** not from the distance of the corners, which a spline that ends across a gap can raise.
- **Circles and slanted lines stay refused** until P4-27 gives them their exact surfaces. Given as splines they are built.
- **The report names a full turn as before.** A pole is a `RingVertex` and the seam a `RingEdge`, both in ring 0, at the positions of the profile's corner and edge.

## Rejected

All are the author's own; no source gives them, except where one is named.

- A ring at one point in `build_layered`, with a small circle at the pole. No edge can be that short, and docs/design.md has a marker there and not an edge.
- A new error for a spline next to a cylinder. P4-26a builds that side, and the variant would then never be returned, as `ClearOfAxis` is not now.
- Naming the cylinder and not the spline in that error. The cylinder is built next to anything else.
- The angle as the parameter of the circle, with a fitted p-curve on the spline side. docs/plan.md leaves that to P4-26a.
- The distance of the corners, to tell which circle of a flat side is the hole. Flats 1.2 to 1.7 times the linear tolerance long between splines, with gaps of 0.5 to 0.9 of it that lean towards each other, were refused with `WrongLoopWinding`.
- The start of the line against the start of the next edge. It is wrong when the gap at the far end is as long as the flat.
- Judging a pole by where the next edge starts, as [PR 386](0386-take-out-what-is-on-the-axis-after-the-layered-build.md) does for lines. A spline that ends farther off then goes to the axis with it. For a profile made at 1e-2 and turned at 1e-5 that moved an end by 5e-3 without an error.
- Judging both ends for lines too. The end of a line is worked out from its start, and rounding puts it at the tolerance or over it when the corner is one ulp under. Three tests of that limit failed.
- Judging the distance from the axis on the curve and not on its control points. It accepts more, but needs a search with a rule for when to stop. docs/enhancements.md has it as an option.
- Moving any number of near control points on to the axis. If one more than the degree are there, the end among them, a whole piece of the side is a line. The body that this gave passed `validate_geometry`.
- The spline surfaces of `revolve_line` and `revolve_circle` for slanted lines and circles. docs/design.md asks for the exact type where it exists, and P4-27 would change the type of those faces.
- Changing the shortcut of `test_bodies::measure` here. Many tests of other crates rely on it.

## Consequences

- Half a circle as a spline makes a sphere with 2 vertices, 1 edge and 1 face, and a spline dome on a flat base passes both checks.
- Between its poles a side stays the linear tolerance or more from the axis. The curve crosses a line no more often than its control polygon does, so it reaches that distance once beside each pole.
- A curve that is clear of the axis is refused if its control polygon is not (docs/enhancements.md).
- A line square to the axis, or the line on the axis before a spline that starts at a pole, can still be taken to end on the axis from the tolerance or more away, across a gap (docs/enhancements.md).
- Part turns with spline sides, and rings of several edges with splines, are still `UnsupportedSide`. They are the rest of P4-26. Three existing tests assert those refusals and change with them.
- `measure::volume` does not finish for a body whose only vertices are poles. The tests measure the flux from a point off the axis, and docs/enhancements.md has the cause and the options.
- A spline side with weights far apart can be refused, with `RevolveError::Invalid` and `ShellUndecided`: since [PR 397](0397-a-solid-is-the-right-way-out.md) `validate_geometry` has to find the sign of the volume. One outline with weights 1, w, w, 1 was built for w up to 3e4 and refused from 4e4. Below that `Body::volume` can still return a wrong value, with an error that is far too small: 20.996 with an error of 0.039 at w = 2e4 and a target of 0.05, where 41.881 is right. `Body::area` can do that for a body a few thousandths of a millimetre across at its default target. docs/enhancements.md has more figures.

Revisit: `UnsupportedSide` next to a cylinder, with P4-26a; `Turn::check_walls`. Cheap: accepting more breaks no caller.

Revisit: the test on control points, if callers meet it with real profiles; knot insertion in `Turn::spline_drawn_to_axis`. Cheap: accepting more breaks no caller.

Revisit: the end of a line beside the axis, once there is a bound on its rounding; `Turn::new`. It costs callers the profiles that are built now with such a gap.

Revisit: the poles, when P4-27 gives a `Sphere` or a `Cone` a side on the axis; `Turn::poles` and `poles.rs`, which take any side with a seam. Cheap.

## Sources

Lines are as of a23dce6.

- docs/plan.md:1501-1513 (P4-26), 1515-1529 (P4-26a) and 1531-1540 (P4-27); docs/design.md:418-436 (collapsed sides) and 520 ("Exact where the type exists").
- [PR 184](0184-revolved-splines-use-turn-spline-parameter.md): the parameter of a revolved spline.
- [PR 351](0351-collapsed-side-marker-on-halfedge.md): the marker and its halfedge.
- [PR 378](0378-look-for-a-turn-inside-a-step.md): the variation diminishing property of a spline with positive weights, used before.
- [PR 385](0385-part-turns-are-layered-solids-with-arcs-as-uprights.md) and [PR 386](0386-take-out-what-is-on-the-axis-after-the-layered-build.md): the stack, the roles, and what is on the axis.
- crates/construct/src/revolve.rs:272 (`revolve_spline`); crates/nurbs/src/analytic.rs:69 (`from_circle`) and 121 (`from_circle_on_plane`).
- crates/kernel/src/revolve.rs:395 (the end of a spline, in `Turn::new`), 472 (`Turn::on_axis`), 491 (`Turn::runs_outward`), 505 (`Turn::by_spline`), 513 (`Turn::edges_off_axis`), 582 (`Turn::spline_drawn_to_axis`), 640 (`Turn::check_walls`), 652 (`Turn::poles`) and 681 (`Turn::still`); crates/kernel/src/poles.rs:56 (`add_poles`) and 97 (`build_between_poles`).
- Tests: crates/kernel/tests/revolve_poles.rs and crates/kernel/tests/revolve_poles_boundaries.rs.
- No other kernel was consulted.

Edit (2026-12-26): PR #PRNUM builds the rest of P4-26. Part turns take spline sides and poles, and a profile of several edges clear of the axis takes splines all the way, so those are no longer `UnsupportedSide`. The three tests that asserted it now ask for the bodies (docs/test-changes.md).

Edit (2026-12-26): PR #PRNUM builds P4-26a. A spline next to a line along the axis is no longer `UnsupportedSide`, and `Turn::check_walls` is removed, which closes the first Revisit line above.
