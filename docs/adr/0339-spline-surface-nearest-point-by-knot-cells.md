## PR #339 — 2026-12-19

Nearest point on a `NurbsSurface` (the spline half of P5-4's nearest point). Chosen: an inherent `NurbsSurface::nearest_point(p, tolerance)` returning `SurfaceNearest`, as PR #258 (docs/decisions/PR-258.md:3) and #336 did, and `SurfaceNearest::new` (additive, so the nurbs crate can build it; `SurfaceNearest` is `#[non_exhaustive]`). Conventions as P5-4's: the result is clamped to the domain (PR-258.md:5); a tie within the linear tolerance, exactly the tolerance included, between two feet more than the tolerance apart is `AmbiguousNearest` (PR-258.md:7-8); a foot on a closed direction's seam returns the start of the domain, as #336's `best_angle` does. The shared helpers of #338 are not depended on (it may be unmerged); none were needed.

Method, the author's own, no source: every knot-span cell is smooth, so each cell is searched alone. The distance is sampled on `3 * (degree + 1)` steps per parameter, each sampled local minimum seeds a safeguarded Newton descent in (u, v) held inside the cell (a step is halved until it does not lengthen the distance; a direction that is not a descent direction is replaced by the steepest one), and a minimum on a cell edge that is a knot or a seam counts only if the one-sided slope across it does not fall. Every candidate is a minimum of its cell; the nearest wins and equal distances go to the smaller parameters. A direction is closed if its two domain edges agree within the linear tolerance at the knots and span middles of the other parameter.

A foot where the normal is undefined (a pole, a collapsed side) returns `UndefinedNormal`, following the task text literally. Provisional.
Revisit: a pole or collapsed side is a well-defined foot; return it as a foot (needs a result shape or flag, public, so GP's call); the change is one branch at the end of `nearest_point` plus tests.

Rejected, all the author's own:
- Newton over the whole domain with no cell restriction: it crosses knot lines, where the derivatives jump, and has no way to say a minimum on a knot line is real.
- Iterating through the seam of a closed direction (wrapping the parameter): the seam is a knot line of the same smooth surface, so the slope check across it is enough, and wrapping would make a foot on it appear twice with different parameters.
- Always-`AmbiguousNearest` for a foot on a closed seam: it is one foot, and the start of the domain is returned (#336).
- Returning a pole's foot instead of `UndefinedNormal`: see Revisit above.
- Accepting a step only if it strictly shortens the distance: near a minimum the distance is flat to rounding, so the step to a foot within 1e-9 of an edge was refused and the foot stayed on the edge; a step that does not lengthen it is accepted.

Limits (docs/enhancements.md): minima narrower than a sample step are missed; there is no pruning by control-point hull, so the cost grows with the cells; at a corner of two seams each direction is checked separately.

Sources: PR-258.md:3-8, PR-336.md (conventions), crates/nurbs/src/surface.rs:528 (`derivatives_from`, one-sided partials) and :568 (`normal`, `UndefinedNormal`), crates/geometry (`SurfaceNearest`, `AmbiguousNearest`).

Edit (2026-12-23): the slope across a knot line or a seam was compared with a bound relative to the distance from the point, which is itself only rounding for a point on the surface. Both cells could then refuse a foot on the line, and the answer was a far point or `Overflow`. A foot that passes only with an allowance for the rounding of the coordinates now counts if no foot that passes without it is as near to within the tolerance (`ROUNDING` and `trusted` in crates/nurbs/src/nearest_point_surface.rs; a fix from the release 0.7.0 freeze checks, PR #366).
