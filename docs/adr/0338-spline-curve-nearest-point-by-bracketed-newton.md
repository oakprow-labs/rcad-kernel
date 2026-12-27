## PR #338 — 2026-12-19

Nearest point on a spline curve (P5-4's conventions, for `NurbsCurve`). Chosen: an inherent `NurbsCurve::nearest_point(p, tolerance) -> Result<CurveNearest, GeometryError>` in `nurbs` (crates/nurbs/src/nearest_point.rs), as PR #258 did for the analytic curves (docs/decisions/PR-258.md:3). `nurbs` already depends on `geometry`, so there is no cycle and no new edge. Conventions as P5-4's: the parameter is inside the domain, ends clamp (`clamp` at crates/geometry/src/nearest_point.rs:55), `AmbiguousNearest` on a tie with `<=` on the tolerance (PR-258.md:7-8), `NonFinitePoint` and `Overflow` as the other shapes.

Method, derived from first principles, no source: the distance is stationary where g(u) = C'(u) . (C(u) - p) is zero, a minimum where g goes from negative to non-negative. Each knot span is smooth, so g is sampled at `8 * (degree + 1)` steps per span with one-sided derivatives at the knots (`derivatives_from`); each sign change gets Newton steps held inside its bracket, with bisection when a step leaves it or g is not rising; a root within a float of a bracket end snaps to that end. Knots and the domain's ends are candidates where the one-sided g allows a minimum (exactly zero counts, `<=` as in PR-258). The nearest candidate wins, equal distances to the smaller parameter.

Tie: two candidates more than the linear tolerance apart whose distances differ by at most the tolerance are `AmbiguousNearest`. Only local minima count, so a knot that is no minimum cannot cause one. Closed curve: ends within the linear tolerance of each other make the seam one place, a minimum only if the distance falls into the end and rises out of the start, and the start is its candidate.

`CurveNearest` is `#[non_exhaustive]`, which `nurbs` cannot construct, so `geometry` gains `CurveNearest::new(parameter, distance)`, additive.

`NurbsCurve2` has none: P5-4 has no 2D convention (no `Point2` nearest result, no 2D ambiguity rule), so a p-curve nearest point would be a new public shape. See Revisit.

Rejected, all the author's own:
- Sampling distance and refining the best sample only: loses minima of several feet, and ties need every local minimum.
- Newton from sample seeds without brackets: can leave the span or jump to another minimum.
- Treating every knot and both ends as candidates: a non-minimum end within the tolerance of the best distance gave false ties.
- Treating a closed curve's ends as two ends: a smooth seam then had a false tie, found while writing the seam tests.
- A new result type in `nurbs`, or a trait method (PR-258.md:3).

Revisit:
- Feet closer than a sample step can be missed (docs/enhancements.md); a certified root bound would replace the scan, contained in nearest_point.rs.
- `NurbsCurve2::nearest_point` needs GP's call on a 2D result type (public name); until then none.
- The closed-curve rule picks the seam's start even if the end's foot is nearer by up to the tolerance; `<` instead of `<=` in the closed test is one comparison and its boundary test.

Sources: docs/decisions/PR-258.md, PR-336.md; crates/geometry/src/nearest_point.rs:55 (`clamp`), :16-29 (`CurveNearest`); crates/nurbs/src/curve.rs `Curve::derivatives_from`; docs/enhancements.md (the entry on placing a point, and the new one on missed minima).
