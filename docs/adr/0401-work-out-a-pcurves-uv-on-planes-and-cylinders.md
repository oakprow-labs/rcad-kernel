# 401. Work out a p-curve's (u, v) on planes and cylinders

Status: accepted, 2026-12-25.

## Context

`fit_pcurve` needs the `(u, v)` of a curve's points. Until now the caller had to give a map for them ([PR #392](0392-fit-a-p-curve-with-a-bound-of-at-most-twice-its-error.md)). Task S7 asks for a closed form on analytic surfaces where there is no map (docs/plan.md, S7). This is slice 6, for a plane and a cylinder. Two things can go wrong. A point on a cylinder gives its angle only up to whole turns, and a wrong turn could go unnoticed. And a point in space rounds by its distance from the world origin, while the surface's domain is exact, so an edge along the edge of the domain comes out outside it ([PR #393](0393-hold-a-fitted-p-curve-inside-its-surface-domain.md)).

## Decision

- **`None` means "work it out" on a `Plane` and a `Cylinder`.** `(u, v)` is the point's place in the surface's own frame. Since PR #392 it was `NoParameterMap` there. On a spline surface it stays that, and the caller gives a map. A cone, a sphere and a torus are still `UnsupportedSurface`. No public name is new.
- **The rustdoc tells callers to try `closed_form_pcurve` first.** `fit_pcurve` does not call it.
- **The angle on a cylinder is a function of the curve's parameter alone.** Before the first fit, the curve is cut into parts that each turn less than half a turn about the axis. The angle is followed from the middle of one part to the next. Asked at any parameter, in any order, the map gives the same angle, and the samples have no say in it.
- **A part counts as one only if all of it is shown to be less than a quarter of a turn from its middle (`<`).** That is tested on points whose convex hull holds the part: the ends of a line, the control points of a spline cut to the part, and for an arc its ends and the point where the tangents there meet. An arc of half a turn or more has no such point and is cut.
- **The path is on the lowest turn that has none of it before the start of the domain.** If it fits in the domain at all, it does there, since a cylinder's domain is at most a turn. A line up the seam is at the start of the domain.
- **The lowest angle is taken from the ends and middles of the parts, and from `degree + 1` Chebyshev points inside each span of a spline.** A path can leave the seam and come back between the parts. On a span it is beside the seam by a polynomial of that degree over the weight, which between those points is not much larger than at them. An arc or a line needs no more points.
- **A curve with no angle is an error.** That is one that meets the axis, up to rounding (`<=`), or one so fast that two `f64`s next to each other do not say which way it goes round. The error is `GeometryError::AmbiguousNearest`, with the point.
- **A `u` or `v` that is beside an end of the domain by rounding only is taken to be that end**, on either side (`<=`). Rounding is `32 * EPSILON` times the end itself plus the terms that points of the curve and of the surface are added up from, over the surface's speed in that parameter. These are the terms of the allowance in the bound ([ADR 0382](0382-bound-the-3d-error-of-a-p-curve.md)).
- **That cannot hide a curve that is really outside.** In each of `u` and `v` the move is never more in space than the allowance in the bound, and the bound that is returned also holds the measured error at that point.
- **S7 is not ticked.** Its text asks for the bound and the closed form on every analytic surface, and cones, spheres and tori have neither.

What was measured, in throwaway release builds, before the points inside the spans were added (they change only the choice of turn):

- Bodies of two faces and four edges, all on the edges of the domain, on tilted surfaces up to 10 m from the origin on each axis, at a request of 1e-6 mm. There were 3,000 of each of eight kinds: planes with straight edges at degrees 1, 3 and 5 and with uneven rational cubics at degree 3, cylinders with arcs and lines at degrees 1, 3 and 5, and cylinders with circles as splines and uneven cubics at degree 3. Without the allowance 209 of 24,000 bodies pass `Body::validate_geometry`, and 89,038 of 96,000 edges are `Geometry` errors. With it all pass.
- The same up to 10 mm, 100 mm and 1 m, with the allowance: all 72,000 bodies pass. The largest move onto an end was 0.06 of the allowance.
- Spline circles of up to 10 m in radius, 1,200 edges at each degree: 4 at degree 3 and 98 at degree 5 miss the request. That is the known limit for jumps in speed (docs/enhancements.md).
- 40,000 random splines and ellipses about an axis, with up to 3 turns, asked at 13 parameters each from last to first: every angle is that of a dense reference, to 4e-15 rad. No curve was cut into more than 50 parts.
- A caller's map from points in space, for 3,000 sides of faces up to 10 m away: some 2,900 are refused, and 56 to 359 if the map has the exact values at the two ends.

## Rejected

From the brief for slice 6:

- Unwrapping `u` along the samples, so that neighbours are under half a turn apart. Samples do not say which way round a curve goes between them. In a test an arc goes 0.68 of a turn between the first two, and the nearest way round is a step back. The map is also asked between samples, to hold the p-curve inside.
- `closed_form_pcurve` inside `fit_pcurve`. It returns an `Arc<dyn Curve2>` that is often not a `NurbsCurve2`.
- `nearest_point` for the `(u, v)`. It clamps to the domain, so a curve outside would look as if it were on the edge.

The rest are the author's own.

- Leaving wrong turns to the bound. It finds most, but not where the request is larger than the cylinder.
- Choosing the turn from the ends and middles of the parts only. A path up the seam with a small bump below it between them was put at the start of the domain and refused.
- Only the two ends of an arc, without the point where the tangents meet. On a thin ellipse that goes round the axis near its tip, both ends can be beside the middle though the arc went round. That is a test.
- Allowing for rounding outside the domain only. All the bodies above pass with it too. But an end can then stay about 1e-12 inside, so the p-curves of two edges do not meet exactly at the corner of the domain.
- The size of the domain as the allowance. A path 1e-5 beside an edge at 0 would be moved onto it if the domain goes on to 1e9.
- A larger `EDGE_SLACK`. It would also loosen what a caller's map may be off by.
- A new error for a curve that meets the axis. The existing one says the same: every angle is as near.
- Building the cone here. A map alone is no use without a bound on its partials, and that needs its own tests.

## Consequences

- An edge along the edge of the domain of a plane or a cylinder fits without a map, however far from the origin the face is, as far as was measured.
- A path that goes below the seam by only a few times rounding, or by more on a spline with weights very far apart, may be missed by the points inside the spans. It is then refused, or accepted as in the next point but one.
- A caller's map from points in space gets no such allowance (docs/enhancements.md).
- A path that is found across the seam is still an error, with a map or without one. Two kinds with both ends inside can be accepted. If the request is at least as large as the path goes across, the p-curve may stay in the domain. And if the path goes across and back between the points that are looked at, the p-curve goes across there too, even by more than the request (docs/enhancements.md, "A fitted p-curve is held inside its surface's domain only where the check samples it"). In a check, one went 5e-6 mm across at a request of 1e-6 mm.
- A spline with weights very far apart has a large allowance, as in the bound. So has its distance from the axis, and it can then be refused as `AmbiguousNearest`.
- P5-12 depends on S7, which stays open until cones, spheres and tori are in, or the plan is changed.

Revisit: when a p-curve is fitted on a cone, a sphere or a torus; an arm in `surface_bounds` and one in `OwnMap` (docs/enhancements.md). A cone is a few lines. A torus also needs its second angle followed, and the test on the hull is for a straight axis. Adding them breaks nobody.

Revisit: if edges on spline surfaces turn up with no known `(u, v)`; a search that follows the curve with `NurbsSurface::nearest_point` (docs/enhancements.md). A task of its own.

Revisit: if a caller needs to tell a curve that meets the axis from other `AmbiguousNearest` errors; a variant of `FitError`, which is `#[non_exhaustive]`. Callers that match the present error would then have to change.

## Sources

Line numbers are as of 3f0065d.

- docs/plan.md:782 (S7), :1748 (P5-12) and :848 (G4's table of exact cases).
- docs/enhancements.md:1739, "The bound on a p-curve's error knows planes, cylinders and splines only", :1769, "A p-curve fit on a spline surface needs the caller's map", and :1843, "A fitted p-curve is held inside its surface's domain only where the check samples it".
- Code: crates/fit/src/pcurve_map.rs:35 (`rounding`), :41 (`held`), :66 (`OwnMap`), :132 (`cut_into_parts`), :203 (`on_turn_of`), :211 (`inside_spans`), :230 (`hull`); crates/fit/src/pcurve_fit.rs:284 (`fit_pcurve`); crates/fit/src/pcurve_bound.rs:32 (`ROUNDING`); crates/nurbs/src/curve.rs:161 (`restrict`); crates/geometry/src/error.rs:73 (`AmbiguousNearest`); crates/topology/src/geometric.rs:234 (what an edge stores).
- Tests: crates/fit/tests/pcurve_without_a_map.rs, the unit tests in crates/fit/src/pcurve_map.rs, and crates/topology/tests/fitted_pcurve_on_the_edge.rs.
- Earlier decisions: [PR #382](0382-bound-the-3d-error-of-a-p-curve.md), [PR #392](0392-fit-a-p-curve-with-a-bound-of-at-most-twice-its-error.md) and [PR #393](0393-hold-a-fitted-p-curve-inside-its-surface-domain.md).
- That a spline with positive weights lies in the convex hull of its control points: L. Piegl and W. Tiller, *The NURBS Book*, listed in docs/design.md. It was not opened for this.
- No other kernel's code was read.
