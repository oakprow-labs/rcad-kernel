# 418. Cylinder pairs with a closed form are judged by distances over their patches

Status: accepted, 2026-12-25.

## Context

P5-14 asks for two cylinders with parallel axes, with one axis, and with equal radii and axes that meet. Inputs are only known to the linear tolerance `T`, so no pair is exactly any of these. P5-13 already fixed how a gap, a shallow cut and the clipping of a curve are judged.

## Decision

- One surface: either patch is everywhere less than `T` (`<`) from the other's carrier. The deviation is the first patch's if that qualifies, else the second's.
- The largest distance of a patch from the other carrier is solved for: at the ends of the turn, where the distance is stationary round each rim (the zeros of a trigonometric polynomial of degree 2) and on the rulings that reach the other axis. Where the axes are offset, the offset and the radius are added as vectors before the length is taken.
- The facing is that of the two normals at the middle of the patch that gives the deviation.
- Parallel: the axes are less than 45 degrees apart and `s (h + s d) < T`, with `s` the sine of the angle, `h` the shorter height and `d` the larger diameter.
- For parallel axes, the gap `g` between the two circles is judged halfway along where both patches reach: nothing if `g >= T`, one touching line if `|g| < T`, two lines if `g <= -T`. The shallow cut rule is shared with a plane along a cylinder's axis.
- Radii that differ by less than `T` are one radius. Where such circles are not outside each other and cut by less than `T`, and by more than the distances round by, neither side of the offset is the nearer one: the result is the lines of the cut that are inside both patches. Where neither is, it is a touching line on each side of the offset where the line is inside and the surfaces are less than `T` (`<`) apart. Away from the axis of the larger radius they are the depth of the cut apart, which is always less than `T`. Towards it they are the distance of the axes plus the difference of the radii apart.
- Where both lines of such a cut are less than `T` (`<`) from the touching line on the side away from the axis of the larger radius, and that line is inside both patches, it is the result, as for other pairs. At exactly one radius of `T` or more the lines are never that near it, so the radii tell the side, and it stays when both are moved.
- The offset between the axes is built from the difference of the origins and made square to the first axis. Where the lines of a cut are is worked out from `(r - s)(r + s)`.
- Elsewhere the touching line is halfway between the circles where they are nearest.
- Two ellipses: the radii differ by less than `T`, both are `T` or more, and the axes as lines pass less than `T` apart. They lie in the planes that halve the angle between the axes, have the mean radius, and are centred halfway between the nearest points of the axes.
- Their crossings are the existing `Crossing` points, given where two curves of the result pass. No new public name.
- The clip to a cylinder's turn takes the angle about that cylinder's axis, not the ellipse's own angle.
- The pair is put in one fixed order before solving, so that swapping the surfaces gives the same points.
- A line of two cylinders has parameter 0 halfway along, where its p-curve takes its angle.
- An ellipse that rounding takes past a rim, by less than the excess that is held as a matter of course, is held inside too where the plain fit refuses it.
- Every other pair is `UnsupportedSurface`, never an empty result.

## Rejected

- A bare angle tolerance for parallel axes: the same angle is a different distance on patches of different heights. The author's own.
- Coincidence judged on whole carriers: it ignores the extent of the patches, and P5-13 judges patches. The author's own.
- The facing always `Same`: wrong for a patch that touches from outside. The author's own, which this branch did until review.
- A fixed set of angles for the farthest distance: a lean and an offset together put the largest distance between them. The author's own, which this branch did until review.
- The squared distance to the other axis expanded into terms of the radius and the offset: a sliver of a large cylinder against a thin one loses its digits, by up to 0.43 `T` at radii near 10 m. The author's own, which this branch did until review.
- One touching line for circles of one radius, on a side set by the order of the two cylinders: the order ends in world coordinates, so moving both moved the line across by a whole diameter. The author's own, which this branch did until review.
- The two lines of the cut however near they are: on very thin pipes they were less than `T` apart, one curve reported twice. The author's own, which this branch did until review.
- Judging that nearness by half the distance between the lines alone, for radii well over `T`: it needs a number for well over, and leaves out the thin pipes under it. The author's own.
- A touching line on either side of the offset whatever the distance there: towards the second axis the surfaces can be almost 3 `T` apart, which gave refusals, and contact where nothing touches. The author's own, which this branch did until review.
- Choosing that side from how each cylinder sees the other: a pair that a half turn swaps has no side at all, and the comparisons would need rounding bands. The author's own.
- Only exactly equal radii as one radius: this is judged by a distance, as for the ellipses. The author's own.
- `(apart - s)(apart + s) + r^2` for where the lines of a cut are: two large radii lose their digits and the lines leave the cylinders. The author's own, which this branch did until review.
- Counting any excess past a rim as one to hold: the held fit has only part of `T`, so more pairs near the limit would be refused. The author's own.
- Solving only exactly equal radii and exactly meeting axes: placed or imported shapes rarely agree to the last bit. The author's own.
- Lines that start at parameter 0 at one end: a leaning line's p-curve would be off by twice as much. The author's own.
- Clipping to a turn by the ellipse's own angle: arcs ended outside the turn. The author's own.
- A new kind of point for the crossings: `Crossing` already says it. The author's own.

## Consequences

- One touching line stands for the lines of a cut up to about `sqrt(2 r s T / |r - s|)` from it where one cylinder is inside a wider one, far more than for a plane.
  Revisit: if the face operations need the edges of a press fit; return the two lines in `touching_or_crossing` in `clip.rs`, for planes and cylinders alike. Cheap before release, a change of behaviour after it.
- The result steps from one line to two as the radius difference drops under `T`.
  Revisit: if the face operations need one edge where two equal pipes nearly coincide; choose a side in `lines` in `cylinder_cylinder.rs`. A change of behaviour after release.
- The ellipses are within `T` of both surfaces, but at a small angle `a` between the axes the exact curves can be about `sqrt(2 r d) / sin a` from them near a crossing, with `d` the larger of the miss and the radius difference. A small patch there can get `Empty`. Once the radius difference and the miss add up to about `T`, a rim that cuts an ellipse can make the pair `ToleranceNotMet`.
  Revisit: if the face operations need the exact curve there; give such pairs to the general solver (P5-15) by tightening the test in `ellipses` in `cylinder_cylinder.rs`.
- Cylinders that are almost one surface have poorly placed lines: moving both can move a line by more than `T`, through the rounding of the moved origins, and further the larger the radius. At the default `T`, moved up to 10 m, with axes 8e-6 mm apart halfway up and parting, the worst seen was 1.2 `T` for a radius of 50 mm, 8 `T` for 500 mm, 32 `T` for 2000 mm and 157 `T` (0.0016 mm) for 10000 mm. With parallel axes 1.1e-5 mm apart it was 0.5, 5, 20 and 98 `T`. Patches that are one only where both reach are not `Coincident`.
  Revisit: with the same limit of planes; measure the gap over the shared region in `coincidence`.
- A turn that is a full one but for a slit narrower than `T`, just where the touching line is, can still get two lines less than `T` apart.
  Revisit: if a caller meets one; give one of the two in `lines` in `cylinder_cylinder.rs`. Cheap.
- The clipping of conics is shared between the plane and cylinder module and this one, and the p-curve fallback serves both. Reversing either is internal and cheap.

## Sources

- docs/plan.md:1767 (P5-14) and docs/plan.md:1775 (P5-15).
- The decisions of #416 and #417 (both parts of P5-13): [ADR 0416](0416-intersect-planes-by-distances-over-the-patches.md) and [ADR 0417](0417-cut-a-leaning-plane-with-a-cylinder-in-a-circle-or-an.md).
- crates/intersect/src/surfaces/cylinder_cylinder.rs:15 (`coincidence`), :32 (`facing`), :50 (`farthest_from`), :176 (`lines`), :286 (`ellipses`).
- crates/intersect/src/surfaces/clip.rs:70 (`touching_or_crossing`).
- crates/intersect/src/surfaces/arcs.rs:117 (`Turn`).
- crates/intersect/src/pcurve.rs:185 (`past_heights`), :296 (`intersection_pcurve`).
- crates/intersect/src/curve_surface/trig.rs (`zeros`).
