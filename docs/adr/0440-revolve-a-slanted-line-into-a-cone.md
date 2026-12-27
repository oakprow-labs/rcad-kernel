# 440. A slanted line revolves into a Cone judged in the profile's plane

Status: proposed, 2026-12-26.

## Context

P4-27 replaces the spline surfaces that P4-8 gave with exact types. This is its first part, the `Cone`. A `Cone` widens as `v` grows and `u` goes counter-clockwise about its `z`, while a line may get farther from the axis either way along it. A profile may be out of the plane through the axis by less than the linear tolerance, so a line may be skew to the axis.

## Decision

- The cone's `z` is the axis, or the axis reversed, whichever way the line gets farther from the axis. Its origin is the foot of the line's start, and `v` runs from 0 there.
- Its `x` is towards the farther end, as for a `Plane` (ADR 0185). With `z` reversed, `u` is the negative of the angle, over `[-angle, 0]`.
- For a line whose ends are out of the profile's plane by different amounts, the half angle is the angle in that plane. The cone is then off the line by no more than an end is out. A line within the angular tolerance of the axis by that angle is a `Cylinder` of the start's in-plane radius, or of the end's if the start is moved to the axis, so the radius is never negative.
- An end under the linear tolerance from the axis (`<`), or whose signed distance in the profile's plane is not positive, is the apex, on the axis exactly.
- `deviation` of a cone is the larger of the apex end's distance from the axis and an end's distance out of the profile's plane, each 0 where it is only rounding (16 epsilon of the coordinates' size).
- For a half angle over an eighth of a turn, `v` comes from the radius in the profile's plane and `tan(half_angle)`, so the radius is held on a nearly flat cone.
- In the kernel the outline's corner decides where the apex is. An end whose corner is on the axis is put there before `revolve_line` sees the line. If the corner is clear of the axis but the line's worked-out end rounds under the tolerance, the cone is made again through the line's own ends. The kernel refuses a side whose `deviation` reaches the linear tolerance.
- A cone side takes the angle, so a spline beside it gets the fitted p-curve of P4-26a. A cone that reaches the axis has a pole marker, as a spline side does.
- `RevolvedSurface` is `#[non_exhaustive]`.
- A line past `MAX_KNOT` stays refused.
- What `Cone::new` refuses is refused: a line whose part in the profile's plane is under the linear tolerance long, a line from the axis to a radius of the linear tolerance, with a coarse angular tolerance a line that an end moved to the axis turns square to it (`ConeIsPlane`), and `PastApex` for a line of a very small angle that ends on the axis far from the origin (recorded in docs/enhancements.md).

## Rejected

All are the author's own; no source gives them.

- A frame whose `x` is the radial of the line's start. An offset of the start out of the plane is magnified by the ratio of the two radii.
- A frame whose `x` is the radial at the end of the turn, to keep `u` in `[0, angle]`. The seam and the start's p-curve would carry the rounding of the turn.
- The half angle from the line's direction for a skew line. It counts the sideways part as widening, and the cone misses the line by up to 1.41 times the offset.
- The angle in the plane for every line. It is worked out from two radii and differs by rounding from the direction's, at the thresholds.
- `v` as the line's parameter. A `Cone` defines `v` as a height.
- `v` from the line's own height on a nearly flat cone. The error grows as the tilt falls.
- A negative radius at the start, or a `v` that does not run from 0 there, for an end past the axis. `Cone::new` takes no negative radius.
- Keeping the apex off the axis where the line's end is. The pole's vertex is on the axis.
- Taking the radius of the corner, not of the line's end, for a cone made again. The two are the same to rounding, but across a gap the corner is the next line's, and the cone would miss its own line.
- A `deviation` of 0 for an end out of the profile's plane.
- Accepting lines past `MAX_KNOT`, which would change what is refused.

## Consequences

- `revolve_line` moves a cone's near-axis end, where a spline surface keeps it.
- A few extreme lines that a spline surface took are refused.
- A cone or a cylinder of a profile a little out of the axis plane misses the caps by under the tolerance. For a small body far from the origin that puts `volume` off by more than its error (recorded in docs/enhancements.md).
- Part 2 adds `Sphere` and `Torus` to `RevolvedSurface` without another break.

Revisit: if callers want `u` in `[0, angle]` on every cone; the frame in `cone` (crates/construct/src/revolve.rs) and the arcs in `slant` (crates/kernel/src/revolve.rs). Costly once callers store p-curves on these surfaces.

Revisit: the `MAX_KNOT` refusal, if a caller meets it; drop the `from_line` call in `cone`. Cheap: accepting more breaks no caller.

Revisit: the `PastApex` refusal, if a caller meets it; take the angle from the two radii in `revolve_line` when an end is the apex. Cheap.

## Sources

docs/plan.md, P4-27 and P4-26a; docs/adr/0184, 0185, 0407, 0435 and 0436; crates/geometry/src/cone.rs. No other kernel was consulted.

Appended to docs/adr/0185-near-perpendicular-lines-revolve-to-planes.md:

Edit (2026-12-26): PR #440 makes a slanted line a `Cone`, not a spline surface. Its `v` is the height along the cone's axis, not the line's parameter.

Appended to docs/adr/0407-a-pole-is-added-to-the-stack-of-a-full-turn.md:

Edit (2026-12-26): PR #440 builds slanted lines as cones, with poles at their apexes. Circles stay refused until the rest of P4-27.
