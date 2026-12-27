# 461. Fit p-curves on every analytic surface and cut spline p-curves at every break

Status: accepted, 2026-12-27.

## Context
Closing task S7, and all of M1 but loops that do not close in (u, v). The bound and the fit of a p-curve knew planes, cylinders and splines only. Area and volume looked for surface breaks along a p-curve in 16 equal steps, and could miss a spline that turns twice in one, returning a wrong value with a tiny error.

## Decision
- The bound has closed-form partials for a cone (widest at the end of its `v` domain), a sphere and a torus.
- Without a map, (u, v) is read from the point in the surface's frame. The angle about the tube of a torus is followed like the angle about the axis. A part of the curve is accepted when every corner of its hull is within a quarter turn of its middle, about both.
- A curve that ends at a pole or apex takes the angle of its tangent there. One that passes through is `AmbiguousNearest`.
- A `NurbsCurve2` is also searched for break crossings by halving the Bernstein values `w (c - level)` until each part has one sign change or none. Parameters where the values are clearly off the break, and the two ends of the piece where they are not zero, are kept in order, and each change of side between two of them is bisected on the whole span. A crossing on a halving point is found this way, and a touch is not cut.
- Every crossing found from the control points is cut at. It replaces only what the equal steps found for the same level and coordinate within 1e-9 of the piece. None is dropped for being near an end or a crossing of another level.
- M1 stays unticked: a loop that does not close in (u, v) is still measured as given, and a boolean can make one (docs/enhancements.md).

## Rejected
- A method on `geometry::Surface` for the partial bounds, or on `Curve2` for crossings: a public trait change for one caller (the author's own).
- Splitting a path across a pole into two p-curves: a new result type (the author's own).
- More equal steps per piece: it moves the missed case, it does not remove it (the author's own).
- Finding turns from the derivative's control values (docs/enhancements.md, the earlier option 2): the crossing values answer the question directly, rational splines included.
- Cutting at the halving point itself, or at the edge of the values within rounding: the integrand can jump at the break, and the cut then costs more than the returned error (measured, about 1e-14 against 4e-15) (the author's own).
- Dropping a spline crossing that is beside any cut already made: the dropped sliver cost up to about 1e-12 against an error of 4e-15 (measured) (the author's own).

## Consequences
- Area and volume now use a concrete type, `NurbsCurve2`, for extra cuts. A p-curve type from outside the kernel keeps the old limit, and so does a span that cannot be cut out for weights too far apart.
- The own map covers every analytic surface. Spline surfaces still need the caller's map.
- Revisit: a public `Curve2` type outside the kernel matters; add a crossing method to the trait and drop the downcast in `crossings` (crates/topology/src/measure.rs).
- Revisit: a caller needs an edge over a pole unsplit; `fit_pcurve` would return a p-curve per half, a public result change.

## Sources
- docs/plan.md, S7, S8, M1 and G4.
- The variation diminishing property of Bernstein polynomials (G. Farin, Curves and Surfaces for CAGD).
- crates/fit/src/pcurve_map.rs, crates/fit/src/pcurve_bound.rs, crates/topology/src/spline_crossings.rs.

Edit (2026-12-27): PR #PRNUM closes loops that are open in (u, v), the limit this entry gives for leaving M1 unticked. M1 is still unticked: the returned error does not cover p-curves that are off their edges.
