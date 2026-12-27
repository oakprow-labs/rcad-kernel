## PR #184 — 2026-12-13

P4-8 part 1, surfaces of revolution: the types and `revolve_spline`.
- The parameter round the axis is the turn spline's own, P4-1's `AngleMap`: `u_knots` and the circle weights are those of `NurbsCurve::from_circle` for a circle over `[0, angle]`, bit for bit. Rejected: the angle, which no rational surface can follow; keeping it would mean fitting, and the circles would no longer match P4-1's spline circles on neighbouring faces. A `Cylinder` keeps the angle, because its type defines it.
Revisit: no; the surface would have to be fitted, and every face that shares a circle with it would change.
- `u` goes round the axis and `v` along the profile, for every kind. Rejected: the profile in `u` as in extrusion, which disagrees with `Cylinder` (`u` = angle) on the same body.
Revisit: if extrusion changes its order; swap the two in `spline_core` (crates/construct/src/revolve.rs) and in `RevolutionMap::apply`. Cheap until P4-24 relies on it.
- A separate `RevolvedSurface` enum. Rejected: reusing `ExtrudedSurface`, which will never hold `Cone`, `Sphere` or `Torus` (P4-27).
Revisit: cheap; the enum gains variants with P4-27.
- `RevolutionMap::apply` is fallible, with `Geometry(ParameterOutOfDomain)` for an angle outside `[0, turn]`. Rejected: the affine `ParameterMap`, which cannot hold the polar plane map or the turn spline's parameter.
Revisit: no.
- Rows are built as `Q_ij = foot_j + cx_i a_j + cy_i (z x a_j)` from each control point's foot and radial vector, with row 0 copied bit for bit from the profile. Rejected: projecting the control points into the profile plane, which moves the `u = 0` row off the profile, so an offset under the tolerance would not be revolved as given.
Revisit: if a caller needs an exactly planar net; project in `spline_core` and drop the bit-for-bit row.
- A side is collapsed when its end is less than the linear tolerance from the axis (`<`, as `Tolerance::is_zero`). The net is not snapped onto the axis, and the 100x guard band is left to the body operations that make edges (P4-24, P4-26). Rejected: refusing ends between 1x and 100x here, which would refuse sheets the caller may trim; and snapping, which would move the `u = 0` row.
Revisit: if the body operations cannot cope with an unsnapped row; snap in `spline_core`.
- The crossing test on a spline is on its control points: any at or below minus the linear tolerance (`<=`) crosses. Rejected: subdividing until conclusive, which needs a stopping rule. Logged in enhancements.md.
Revisit: if a caller meets a refused curve that does not cross; knot insertion with a depth cap in `Profile::check_crossing`.
- The angle is positive and the axis is signed; a clockwise turn is a turn about the reversed axis, and `TAU` is accepted. Rejected: a signed angle, as P4-7 rejected a signed length.
Revisit: if callers want a signed angle; accept a negative one in `check_angle` and reverse the axis there. Cheap until P4-24 relies on it.
- A turn shorter than the linear tolerance at unit radius still builds its spline: the turn circle is doubled in size until `Circle::new` accepts it, and its control points are divided by the same power of two, which is exact. Rejected: refusing it, since the sweep test is on `r_max * angle`, which a far profile passes.
Revisit: cheap; if `nurbs` gains a turn spline that needs no circle, build it in `Turn::new` and drop the doubling.
- A net control point whose distance from its foot on the axis is more than an `f64` holds is refused with `Nurbs(Overflow)`, though its coordinates fit (a corner of a quarter turn lies `sqrt(2)` radii out). This is stricter than `NurbsCurve::from_circle`, which refuses only a coordinate that does not fit. Rejected: accepting it, since nothing could take its radius.
Revisit: if a caller needs profiles within a factor `sqrt(2)` of the limit; drop the check in `spline_core`. Cheap.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/184; crates/construct/src/revolve.rs:179 `spline_core`; revolve.rs:25 `check_angle`; revolve.rs:110 `check_crossing`; crates/nurbs/src/angle_map.rs:39 `AngleMap::from_circle`; crates/construct/src/revolution.rs:7 `RevolvedSurface`; revolution.rs:122 `RevolutionMap::apply`; crates/construct/src/extrusion.rs:6 `ExtrudedSurface`; crates/numeric/src/tolerance.rs:144 `is_zero`; docs/design.md:525 (rejected: always NURBS); docs/design.md:528 (exact conic parameter); docs/enhancements.md:612 (crossing test on control points). The other rejected options (angle as parameter, profile in `u`, projecting control points, refusing or snapping near-axis ends, subdividing, signed angle, refusing short turns) are the author's own, no source.
