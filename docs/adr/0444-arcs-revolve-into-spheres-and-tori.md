# 444. An arc revolves into a Sphere or a Torus

Status: proposed, 2026-12-26.

## Context

P4-27 replaces the spline surfaces that P4-8 gave with exact types. Part 1 (PR #440) did the `Cone`. This part does arcs. A `Sphere` has its centre on its axis and its latitude in [-pi/2, pi/2]. A `Torus` is refused where it gets to the linear tolerance from its axis or nearer (docs/adr/0187). A profile may be off the axis's plane by less than the linear tolerance, and an arc's centre may be a little off the axis.

## Decision

- **The centre decides the type.** Less than the linear tolerance from the axis (`<`), judged in the profile's plane, is a `Sphere`. At it or more is a `Torus`.
- **A sphere goes through both ends of the arc.** If the centre is a little off the axis, it moves along the perpendicular bisector of the ends to the axis. An arc from pole to pole keeps its own radius.
- **An arc that reaches its axis is `TorusReachesAxis`,** also where only its corner does. The tube may be larger than the ring if the arc stays on the outer part.
- **So is every arc whose centre is the linear tolerance or more past the axis,** however far the arc itself is from the axis, since all of it is on the inner part of its tube. The gently bulged side of a barrel is such an arc: of radius 5 mm about a centre 1 mm past the axis, it is 3 to 4 mm from the axis.
- **The frame keeps the axis as `z`,** so `u` is always the angle of the turn. `v` runs with or against the arc, and its whole turn is chosen so that the middle of the arc is in [-5 pi/8, 11 pi/8).
- **In `revolve_solid` the profile's corner decides what is on the axis,** as for a cone. A sphere's end there is a pole with a marker. The arc is drawn again on its sphere if it goes on to the axis or its centre moved. A torus never has an end on the axis.
- **A corner's circle starts at the profile's own corner,** not at the start of the drawn arc, whose rounding could put it on the other side of the tolerance.
- **`revolve_solid` judges a sphere by how far its centre is from the axis,** not by `deviation`.
- **A corner past a sphere's pole is `UnsupportedSide`,** as for a line. It is past the axis by less than the tolerance, and out of the plane so that it is clear of the axis.

## Rejected

All are the author's own unless a source is named.

- A spline surface for an arc that reaches the axis or is about a centre past it. docs/adr/0113 and 0187 have no spindle shape, and docs/plan.md asks for an error. The caller can still ask for the spline.
- Moving an off-axis centre to the nearest point of the axis and keeping the radius. The ends then miss their corners.
- Turning `z` the other way, as a cone does. A sphere and a torus do not need it, and `u` would run against the turn.
- Drawing the moved arc as a great circle through both ends, or in the plane through the nearer end. Near the axis a tiny distance out of the plane turns that plane a long way: an arc was off by 0.1 mm.
- Judging spheres in `revolve_solid` by `deviation`. It refused half circles just under the tolerance because of second-order terms.
- Choosing `v` so that the middle is in [-pi, pi). Rounding in a turned placement moved an arc centred at pi by a whole turn.

## Consequences

- `revolve_circle` no longer returns a spline, and the `v` of its map is the latitude or the tube angle.
- A gently bulged side, such as a barrel's, whose centre is past the axis was a spline surface from `revolve_circle` and is now refused. This is a common shape. Given as a spline, from `NurbsCurve::from_circle`, it is turned by `revolve_spline` and built by `revolve_solid`.
- An arc that ends on or touches the axis off its centre has to be given as a spline too. `revolve_solid` builds that only if its control points stay on the profile's side.
- The distance in `TorusReachesAxis` is that of the whole tube. For a centre past the axis it is negative though the arc is clear of the axis (docs/enhancements.md).
- By a part turn, `volume` can be off by more than its error for a small body far from the origin with an axis a little out of the plane. An axis that is only shifted is enough: for half a ball 1 mm across, up to about 0.5 % with a shift of 2e-6 mm, depending on the direction of the axis. For a very small body even the sign can be wrong (docs/enhancements.md).

Revisit: if callers need barrels, lemons, ogives or pointed noses as exact surfaces; add a spindle shape in crates/geometry (docs/enhancements.md, "A torus touching its axis"). Accepting more breaks no caller.

Revisit: if callers want `v` in another range; `Meridian` in crates/construct/src/revolve.rs. Costly once callers store p-curves on these surfaces.

## Sources

docs/plan.md, P4-8, P4-26 and P4-27; docs/adr/0113, 0185, 0187, 0407, 0436 and 0440; crates/geometry/src/sphere.rs and torus.rs. No other kernel was consulted.

Appended to docs/adr/0185-near-perpendicular-lines-revolve-to-planes.md:

Edit (2026-12-26): PR #444 makes `revolve_circle` return a `Sphere` or a `Torus`, not the spline surface of the circle's own spline. The `v` of its map is the latitude or the tube angle, and `apply` still refuses a `t` off the arc. An arc that reaches the axis without being centred on it, or whose centre is the linear tolerance or more past the axis, such as a barrel's side, is refused with `TorusReachesAxis`.

Appended to docs/adr/0187-torus-refused-when-reaching-its-axis.md:

Edit (2026-12-26): PR #444 finishes P4-27 without a spindle or horn torus. `revolve_circle` and `revolve_solid` pass on `TorusReachesAxis` for an arc that reaches the axis, and for one about a centre past the axis, also if the arc is far from it.

Appended to docs/adr/0407-a-pole-is-added-to-the-stack-of-a-full-turn.md:

Edit (2026-12-26): PR #444 builds circles too, as spheres and tori, with a pole where a sphere ends on the axis.

Appended to docs/adr/0440-revolve-a-slanted-line-into-a-cone.md:

Edit (2026-12-26): PR #444 adds `Sphere` and `Torus`, which finishes P4-27. The volume limit recorded here also shows by a part turn when the axis is only shifted out of the plane and does not lean, unless the section has only lines along and square to the axis and is clear of it.
