# 393. Keep a fitted p-curve inside the edge of its surface's domain

Status: accepted, 2026-12-24.

## Context

The geometric check of a body (S3) evaluates the surface at an edge's p-curve, and one `f64` outside the surface's domain is a fault. The rims of a revolved spline (P4-26a) lie exactly on the edge of its domain, so rounding puts points of their fitted p-curves outside. Where a path only touches the edge, the error of the fit does the same, by far more. This is slice 5 of 6 of task S7, on top of `fit_pcurve` ([PR #392](0392-fit-a-p-curve-with-a-bound-of-at-most-twice-its-error.md)). It adds no public name.

## Decision

- **A p-curve that `fit_pcurve` returns is inside the domain at every point where S3 evaluates it**, both ends included. S3 takes 16 equal steps of each piece between the breaks of the curve and of the p-curve. This is checked at the same points and as strictly, with no allowance and no exception. What cannot be had is an error.
- **After each fit, the p-curve is held inside at those points and at the samples of the fit.** If it is past an end of the domain at one, or closer to it (`<`) than 64 EPSILON of its largest control value in that coordinate, its inner control values move away from that end. A value at that end makes the whole move, one at the other end none, and one between them its share. The move is the overshoot, divided by how much of a move the p-curve makes at that parameter, plus the 64 EPSILON. It is at most half the domain.
- **The move is affine, so the spline keeps its shape**, and a move at one end does not undo that at the other.
- **If one move leaves it outside at a point of S3, it is moved again, up to 3 times in all**, and then fitted again with every interval between samples cut in two.
- **The first and last control points stay the map's, bit for bit.** So a map that is outside at one of the two ends, even by one ulp, is a `Geometry` error after the first fit.
- **An edge at 0 needs no room.** A p-curve that is 0 along it does not round, and stays 0.
- **A straight p-curve of degree 1 along the edge gets one knot in the middle**, since it has no other control point that could move. If `max_interior_knots` is 0 it gets none, and one that rounds outside is a `Geometry` error.
- **It is held only where the map is inside, or outside by rounding only.** That is up to 64 EPSILON times the end of the domain that is farther from 0 (`<=`). A p-curve takes up to 25 steps, each of which moves a blend of equal values by at most 3/2 EPSILON.
- **Where the map is further out, nothing is moved.** A p-curve that is as far outside at a sample of the fit is an error at once. One that is outside at another point of S3 is fitted again to more samples, and if they run out the error is `Geometry`.
- **For the bound, a point of the p-curve that is outside by rounding only is evaluated on the edge**, and the allowance grows by that distance times the surface's rate. After the check above, that can only be a point between those of S3. `pcurve_error_bound` stays exact, since it judges a p-curve that somebody else made.
- **The map is asked at the points of S3 too, where the p-curve is at the edge.** An answer that is not finite there is the error that it is at a sample, `NonFinitePoint`, with the index of the next sample.
- **Nothing is shifted by a turn at the seam.** A caller whose path crosses it passes a cylinder with the same frame and radius whose `u` starts with the path, for at most a turn. [PR #315](0315-intersection-result-holds-curves-and-points.md) already lets p-curves run past the domain.

What was measured, in throwaway runs with random shapes. "Outside" is at a point of S3:

- 200 bodies of two faces and four edges, all on the edges of both domains, with maps that are off by 1.2e-13 between their exact ends: at degrees 3 and 5 all pass `Body::validate_geometry`. Before the last fix of this branch 71 and 88 did not. With maps off by 2.4e-13 a fit is refused in 9 and 26 of them, and the others pass.
- Sides of rectangles, 8,000 at each of degrees 1 to 3: all are fitted. At degree 1 with no knot allowed 606 are refused.
- Straight edges, 80,000, at degrees 1 to 25 and an uneven speed over 1 to 10 spans: all are fitted.
- Straight edges with a break at 1e-1 to 1e-7 of the length from an end, 120,000 at degrees 1 to 25: 254 are `PcurveBoundNotMet`, all with a break closer than 1e-5 of the length.
- Straight edges with a map that is off by 2 to 63 EPSILON of the domain's size, 9,000: all are fitted. By 80 to 1,000 EPSILON, 12,000: 2,725 are `Geometry` errors.
- Edges of faces of 1 to 30 mm on tilted planes, with the map worked out from the points in space, 3,000 for each entry: at degrees 3 and 5 none is refused up to 0.1 m from the world origin on each axis, 2 and 2 are up to 1 m, and 117 and 230 are up to 10 m.
- Oblique ellipses that touch the edge, 6,000 at degrees 1 to 9 and requests of 1e-2 to 1e-7 of the radius: 127 are `ToleranceNotMet`, for want of knots or samples, as they are without this change. The others are fitted.
- Oblique ellipses whose map is past the edge at the lowest point, by 1e-16 to 1e-3 of the radius, 6,000: 4,916 are fitted, 963 are `Geometry` errors, and 121 are `ToleranceNotMet`. With a map past by 2 ulps, 6,000 more, there is no `Geometry` error.
- Random splines on a plane that is just the box of their path, 2,000 at degrees 2 to 7 and requests of 1e-2 to 1e-5: all are fitted.
- In all of these no p-curve that was returned is outside. No bound of a single edge is under the true error, at 151 points each. For a map past the edge that was measured on a taller cylinder, for 1,230 fits.
- 2,000 splines away from any edge have the same bits as before.

## Rejected

From the brief for S7:

- Clamping inside de Boor's step. It changes the points of every spline.
- Letting S3 accept a point an ulp outside. It loosens a check that has landed.
- Clamping everything. It hides a wrong map.

The rest are the author's own.

- Accepting a p-curve that is outside by rounding at a point of S3, which this branch did until its last fix. S3 refuses it, by however little: 71 of the 200 bodies above.
- Exceptions for the two ends and for a p-curve with no point to move. S3 has none, so the caller would get an `Ok` and then a fault in the body.
- Fitting to more samples as soon as one move is not enough. It works too, but the finer p-curve has shorter spans at its ends, which raised the bound up to 422 times beside a break near an end. Moving again raised it 3.6 times at most.
- 4 EPSILON of room, which the brief asked for. With one move, 163 of 80,000 straight edges were outside, and none with 16. 64 leaves a margin, and is also what counts as rounding.
- Moving only the control values that are at the edge. This branch did that first. It does nothing for a path that only touches the edge: 1,037 of 26,800 ellipses were refused, and 1,554 were outside.
- Taking the map's points on the edge before the fit, also from the first version. It is not needed any more, and it is wrong for a path that is 1e-5 beside an edge at 0 of a domain that goes on to 1e9.
- Holding the p-curve at the samples of the fit only. Of 11,000 ellipses 391 were still outside.
- Holding it at the points of S3 only. A p-curve that is outside at a sample by the error of its fit is then refused: 32 of 2,000 splines on a plane that is just the box of their path.
- Taking a map that is not finite at a point of S3 as outside there. The caller would then get `Geometry`, or a p-curve, for a map with no answer.
- Returning the error at once where the map and the p-curve are both outside between samples. The next fit is often inside at all the points, even where the map is 1e-4 past the edge between them.
- Refusing every map that is outside at a point that is looked at, wherever the p-curve is. The map is not trusted anywhere else either: it is the p-curve that is measured.
- Moving only the control points near the place that is outside. An ellipse in its own box touches all four edges, and the moves undid each other at degree 7.
- Refusing a p-curve that is outside by the error of its fit. The caller can do nothing about that error, and the map is right.
- Moving the first and last points too. Neighbouring edges meet there.
- Refusing `max_interior_knots` of 0 at degree 1. It is fine for every edge that is away from the edge of the domain.
- The same allowance in `pcurve_error_bound`. It would hide a p-curve that is outside.

## Consequences

- S3 finds no point of a returned p-curve outside its surface, for a body with the same curve, surface and p-curve.
- Between the points of S3 the p-curve is not held (docs/enhancements.md). If the map is outside only there, the p-curve is too, and neither the fit nor S3 has to notice.
- An edge along the edge of the domain can be refused because of rounding: an end of the map that is an ulp outside, a straight p-curve with no knot allowed, or a map that rounds by more than 64 EPSILON of the size of the domain. The last goes with the distance from the world origin, for a map worked out from points in space. Slice 6 has to allow for it.
- A map that is outside can take more rounds before it is refused than it did.
- Along the edge the p-curve is off it by about 1.4e-14 of the value. The bound includes that.
- That is more if the curve has a break very close to an end that is on the edge. S3 takes points between the two, where the p-curve hardly moves with its control points, so these move far to make up for one ulp. The bound can then be over the tolerance, which is `PcurveBoundNotMet`. The numbers are in docs/enhancements.md, for degrees 3 and 25.
- The bound's floor is 8 times the allowance, and that includes how far a point was moved onto the edge, which can be hundreds of times the rest.
- On a short domain far from 0 the room is no longer small. For a cubic along the last row of a patch with `v` in `[1e6, 1e6 + 1e-5]` over 1 mm, the bound stays at 1.8e-3 mm, so a request of 1e-3 is `PcurveBoundNotMet`. With a `v` range of 1e-3 it is 1.8e-5 mm.
- `pcurve_error_bound` can refuse a p-curve that `fit_pcurve` returned, if it samples it very close to an end that is on the edge.
- `fit` repeats the check's number of steps as `CHECK_STEPS`, since it does not depend on `topology`. A test in `topology` fails if that number changes.

Revisit: if other code evaluates p-curves between the points of the check, or curves with a break very near an end on the edge turn up in practice; keep the result of de Boor's step between the two values it blends, in `crates/nurbs/src/deboor.rs`. A few lines, but it changes the last bits of many points for every caller.

Revisit: if the check's steps change; `CHECK_STEPS` in `crates/fit/src/pcurve_fit.rs`. Cheap.

Revisit: if other code needs a p-curve that touches the edge to be inside between the points of the check; hold it where its derivative in `u` or `v` is 0 as well, in `checked_at` (docs/enhancements.md). Cheap to add, but it needs those roots.

Revisit: if a spline is found that rounds by more, the room is too much for a short domain, or slice 6 needs more for maps far from the world origin; `EDGE_SLACK` in `crates/fit/src/pcurve_bound.rs`. Cheap.

Revisit: if a caller needs `pcurve_error_bound` for a p-curve along the edge; give it `with_edge_slack` too. Cheap, but it then accepts what S3 refuses.

## Sources

Line numbers are as of 7e3f101.

- docs/plan.md:782 (S7) and :753 (S3).
- docs/enhancements.md:1743, "A fitted p-curve is held inside its surface's domain only where the check samples it".
- Code: crates/fit/src/pcurve_bound.rs:44 (`EDGE_SLACK`), :59 (`onto_edge`), :278 (`with_edge_slack`), :329 (`sample`); crates/fit/src/pcurve_fit.rs:28 (`CHECK_STEPS`), :33 (`MOST_MOVES`), :249 (`fit_pcurve`), :354 (`with_inner_point`), :381 (`finite`), :392 (`checked_at`), :409 (`held_inside`), :429 (`moved_inside`), :461 (`check_inside`), :495 (`pull_in`); crates/topology/src/geometric.rs:148 (`GEOMETRY_SAMPLES_PER_PIECE`), :575 (the fault) and :618 (`sample_times`); crates/geometry/src/parameter_range.rs:86 (`check`); crates/nurbs/src/deboor.rs:71 (`blend`); crates/intersect/src/result.rs:71 (p-curves past the domain).
- Tests: crates/fit/tests/pcurve_domain_edge.rs, the unit tests of the two files in crates/fit/src, and crates/topology/tests/fitted_pcurve_on_the_edge.rs. They may not count on the last bits of a fit, since `hypot` in the solver and the sines of a map differ between maths libraries, so no choice that a case rests on may be a tie (docs/enhancements.md).
- Earlier decisions: [PR #315](0315-intersection-result-holds-curves-and-points.md), [PR #382](0382-bound-the-3d-error-of-a-p-curve.md) and [PR #392](0392-fit-a-p-curve-with-a-bound-of-at-most-twice-its-error.md).
- No other kernel's code was read.

Edit (2026-12-25): PR #PRNUM allows for the rounding of points far from the world origin where `fit_pcurve` makes the map itself, on a plane and on a cylinder. `EDGE_SLACK` stays as it is, and so does what a caller's map may be off by. Of 3,000 sides of faces up to 10 m from the origin, a map worked out from points in space is refused for 56 to 359 if it has the exact values at the two ends, and for some 2,900 if it has not.
