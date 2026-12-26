# 416. Intersect planes by distances over the patches

Status: accepted, 2026-12-25.

## Context

P5-13 asks for plane with plane and plane with cylinder in closed form, each case decided by a distance across the patches and not by a bare angle. This is part 1: plane with plane, and a plane along a cylinder's axis.

## Decision

- The function is `intersect_surfaces(first, second, tolerance)`, after `intersect_curve_surface`. A pair or placement that is not solved is `IntersectError::UnsupportedSurface`. A curve or p-curve that cannot be had within the tolerance is the new `IntersectError::ToleranceNotMet {}`.
- With T the linear tolerance, two planes are `Coincident` if every point of either patch is `< T` from the other's carrier. The deviation is the first patch's distance if that is `< T`, and the second's if not. No angle is read.
- Otherwise they give the line where the carriers cross, or `Empty` if parallel.
- A plane is along a cylinder's axis if `|n . a| * height < T`, with the height of the cylinder's `v` domain. A height `< T`, or a plane 45 degrees or more from the axis, is not along it. With q the distance in the cross-section from the axis to the plane, halfway up, and r the radius: `Empty` if `q - r >= T`, one `Tangent` line if `|q - r| < T`, two lines if `q - r <= -T`.
- The touching line is halfway between the plane and the cylinder, so that a gap and a lean together stay under T. Two crossing lines are on the cylinder.
- A cut no deeper than `64 eps * size` (`<=`), `size` the sum of the plane's distance from the origin of space and its largest parameter, the cylinder's distance from the origin, its radius and its largest height, is no cut: the touching line is the result however the patches are turned, and `Empty` if the touching line is outside a patch, even where a crossing line is inside both. The distance of a plane from the axis is no better known than that, and a plane tangent to a large cylinder, moved, comes out that deep by rounding alone.
- A deeper cut less than T has crossing lines `h = sqrt(r^2 - q^2)` to each side of the touching line. The touching line stands for them if `h < T`, or if no crossing line is inside both patches `>= T` beyond where the touching line is inside them. Otherwise the crossing lines inside the patches are the result, as `Transversal`.
- A line is cut to both patches, allowing rounding only: `64 eps * size / sine`, at most T across the line, where size is how far the shapes reach from the origin and sine is that of the angle between the carriers where they cross. A line that drifts across an edge by no more than that over the size is along the edge. It may start up to that from the edge and drift by as much again along it, so it can be outside a patch by up to 2T. The turn of a cylinder allows the same length divided by the radius.
- A part shorter than T is an isolated point.

## Rejected

- Both patches within T of the other's carrier before planes coincide (the author's own): a small face on a large one, tilted, would give a line that is poorly determined.
- The gap over the region both patches reach (the author's own): needs a polygon clip and a rule for patches that do not overlap, and the P5-11 checker measures over the first patch. Recorded in docs/enhancements.md.
- An angular tolerance for "parallel" (docs/plan.md P5-13).
- `<=` as in the P5-11 checker (the author's own): the task has `<`, as `numeric::coincident`. The two differ only at exactly T.
- A touching line on the cylinder (the author's own): its distance from the plane can reach 1.5 T, and P5-12 refuses its p-curve.
- The touching line alone for every cut less than T deep (the author's own): a patch that held a crossing line and not the touching line gave `Empty`, losing a real crossing and a shared edge.
- Two lines for every cut with `h >= T` (the author's own): the task asks for one touching line within the tolerance. Recorded in docs/enhancements.md.
- The touching line and the crossing lines together (the author's own): one contact reported twice.
- Reading the depth of a cut as exact (the author's own): a plane exactly tangent to a cylinder of radius 1e3 to 1e4, moved, came out a few ulps deep, with lines 4e-5 to 7e-4 mm apart, and a patch turned in its own plane then gave two `Transversal` lines instead of one `Tangent` line (97 to 324 of 1000 random motions of up to 10 m along each axis, for a square patch 20 mm wide turned by 30 degrees).
- Bounding the sum of start and drift by T, by halving each (the author's own): it changes which lines are found wherever the allowance is capped; the limit is stated as 2T instead and pinned by a test.
- Cutting to patches widened by T (the author's own): curves would leave the domains, against `SurfaceIntersection`'s documentation.
- A rounding allowance that does not depend on the crossing angle or the distance from the origin (the author's own): it lost or shortened lines along shared edges of moved patches.
- Teaching the checker the either-patch rule in this PR (the author's own): a change to test support that can be made on its own.
- An empty result for a pair not solved (the P5-13 task).

## Consequences

- At exactly T of coincidence the result is `Empty`, and the checker would call it a missed coincidence.
- The checker rejects a coincidence that only the second patch qualifies for. Revisit: when a sweep needs the checker on such a pair; measure both patches in `tests/support/mod.rs`.
- A touching line can be up to `sqrt(2 r T)` from the crossing lines, which the checker rejects above 0.01 mm. Where crossing lines are returned instead, the part of the touching line beyond them is dropped. Revisit: if the face operations need the true lines of large shallow cuts; return two lines whenever `h >= T` in `surfaces/plane_cylinder.rs`. Cheap before release, a change of behaviour after it.
- A cut no deeper than `64 eps * size` is touching, and the lines of a cut a few times deeper are poorly placed: on a radius of 1e4 mm and a depth of 1e-9 mm, random moves of up to 10 m put them up to about 2T from the unmoved result. At the origin, a cut at the rounding on that radius has lines 2.4e-3 mm (240 T) to each side of the touching line, further apart for shapes further out, and a patch that holds one of them and not the touching line gets `Empty`. A cut between the rounding at the origin and the rounding far out is a cut at one and touching at the other. Revisit: if the face operations need those cuts settled; refuse a cut between the rounding and a multiple of it as `ToleranceNotMet` in `surfaces/plane_cylinder.rs`. Cheap before release, a new case for every caller after it.
- Revisit: if coplanar faces that overlap in part give lines in the booleans; measure the gap over the shared region in `surfaces/plane_plane.rs`.
- Revisit: if faces that miss by less than T lose their shared edge; widen the cut in `surfaces/clip.rs` and clamp the p-curve. Cheap, inside the crate.
- The names are public, and renaming them after release breaks callers.

## Sources

docs/plan.md P5-13; docs/design.md, Numeric foundations; docs/adr/0314 and 0315; docs/enhancements.md, "A closed form that misses the tolerance is refused, not fitted". No other kernel's code was read.
