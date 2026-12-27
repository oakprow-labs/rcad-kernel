# 438. The curves of two general cylinders are fitted and held near both surfaces by their Bernstein coefficients

Status: accepted, 2026-12-26.

## Context

P5-15 asks for two cylinders with no closed form. On each ruling of one the other is met where a quadratic is zero, and the plan has that formula sampled and fitted. The decision it names is how closeness between samples is bounded. Part 1 covers pairs that are apart and pairs where every ruling of the thinner meets the wider.

## Decision

- With `T` the linear tolerance, `r <= s` the radii and `h` the distance of the axes as lines: `Empty` if `h - r - s >= T`; two curves if `h + r - s <= -T`; otherwise, and if `r < T`, `UnsupportedSurface` until part 2.
- The thinner cylinder carries the parameter: the curve at `t` is on its ruling at the angle `t`, between samples only closely so.
- Each curve is a cubic fitted by `fit::approximate_curve`, to `T / 8` at the samples, with the end points and end slopes of the exact curve. Samples are even in angle, and closer about the two rulings nearest to the wider's surface.
- Between samples, each knot span is taken as a Bezier piece. Its squared distance from each axis is a polynomial of degree 6 in Bernstein form. The convex hull of the coefficients, with halving, shows that it stays between `(r - d)^2` and `(r + d)^2`, with `d` being `T / 4` less a rounding of 64 epsilons times the reach of the shapes.
- Halfway between two samples the fit is also compared with the exact point. It may be off by at most (`<=`) `T / 2` plus that rounding over the sine of the angle between the axes. This is a check at points, not a bound.
- An interval that fails either test gets a sample in its middle, and so do the ones beside it, since a fit swings where close samples meet sparse ones. Past 32,768 samples or 2,000 knots the curve cannot be had.
- A p-curve may have 4,000 knots, where `fit_pcurve` allows 1,000 by itself. Where its fit stalls for want of samples, it is asked for again with only as many knots as it had, so that it runs out of those and goes on to the fit in lengths (below).
- Where a curve or one of its p-curves cannot be had with `T / 2`, it is made again with `4 T`, and then with the distance to the surfaces alone. If that fails too the pair is `ToleranceNotMet`. The result does not say which step was used.
- The stated error of a curve is that of its p-curves, a distance to each surface.
- Where the square of the wider radius is too large for an `f64`, or the half chord of two crossing circles of parallel cylinders, the result is `GeometryError::Overflow`. Both gave `Empty` for surfaces that meet.
- The products that find where a rim cuts a curve are several times that square. Each rim's sum is taken in units of a power of two near the larger of the wider radius and the rim's height, which keeps the same roots. In millimetres they overflowed from a wider radius of about 5e153 mm, the cuts were lost, and pairs that meet gave `Empty` or only points.
- A curve is cut at the angles where it can reach a rim or an end of a turn (roots of trigonometric polynomials of degree 2) and where it turns round, so that a graze is found. The middle of each piece decides, with the rounding allowance of a conic.
- Where a curve passes an end, rounding allows a short piece at most `T` and any other at most `T / 2`. Among neighbouring pieces that hold, one that is neither inside at its middle nor within that `T / 2` at both ends and the middle is not added to those that are, so two rims a little apart are not run together. Where none of them is, a piece is kept if it holds at both its ends, and otherwise its ends are points where they hold.
- A fitted curve can be past a rim: at the end of an arc, where the height changes steeply with the angle, or between samples. Its p-curve is then held inside the rim as an ellipse's is (P5-14). How far it can be is bounded on each Bezier piece from the heights of the control points.
- `fit::fit_pcurve` fits `u` and `v` to one figure. Where that runs out of knots it fits each as the length it covers on the surface, within the tolerance over 8. Fits that succeeded before are unchanged.

## Rejected

- Lowering the radius at which `Overflow` is returned to where 16 times its square overflows: it rests on how large the coefficients happen to be, and heights can make them overflow too. The author's own.
- 1,000 knots and 10,000 samples for a p-curve and no second request, which this branch had until review: where the radii are 80 mm or more and within 5% of each other, 24 of 60 curves were loosened to over `T` from the exact one, the worst to 882 `T` (1,432 `T` in the review's set). It took the same total time. The author's own.
- 40,000 samples for a p-curve instead of the second request: wide pairs took up to 83 s where they take 24 s, and one of 5 m was still loosened. The author's own.
- Going on to lengths inside `fit_pcurve` when the samples run out: three of its tests pin the error it gives there. The author's own.
- Only the distance to both surfaces: where the surfaces cross flatly the curve slid along them by up to 1,673 `T` in 300 pairs that barely stay inside. Beside a rim it passed the rim by more than its p-curve could take, and 19 of 100 grazing rims at 1 degree were refused. The author's own.
- A second request also where the bound is over the tolerance for want of samples, with 20,000 or 40,000 samples or with 1,000 or 2,000 knots: the refused pair tried (radii 9000 and 12000 mm) stayed refused, after up to 3 min instead of 28 s. The author's own.
- `T / 2` from the exact curve or an error: 5 of 268 wide and nearly parallel pairs would be refused, whose p-curves need still more samples. The author's own.
- Stopping at 512 samples of the curve: 7 of 40 grazing rims at 0.1 degrees are refused, and 19 of 40 at 384 samples. The author's own.
- Denser sampling alone: it says nothing about what is between samples. The author's own.
- A Taylor bound against the exact curve, as `fit::pcurve_error_bound` uses (crates/fit/src/pcurve_bound.rs): the derivatives of the exact curve grow without limit as the thinner comes to touch the wider. The author's own.
- A sag bound with the distances at the ends of chords: the distance of a chord from a cylinder is not bounded by the distances of its ends. The author's own.
- The p-curve bounds as the only certificate: far more costly, and they do not say where to add samples. The author's own.
- Exact extrema of each polynomial of degree 6 from the roots of its derivative: the roots carry an error of their own. The author's own.
- Holding only the end points of an arc inside a rim: the curve can pass the rim between samples. The author's own.
- The full `T` for every piece, however long: where two rims cut a curve a little apart, the short piece joined a long arc and took it up to `2 T` past a rim, where its p-curve could not be made. The author's own.
- `T / 2` for every piece: touches and corners up to `T` away would be lost. The author's own.
- Fitting `u` and `v` as lengths from the start: it changes a figure that five tests of `fit` pin. The author's own.

## Consequences

- Every point of a fitted curve is within `T / 4` of both carriers before its p-curves.
- Measured distance to the exact curve at the default tolerance, on whole cylinders with random seams: at most 0.79 `T` in 830 pairs with the axes 0.01 rad or more apart and thinner radii of 0.5 mm to 3 m, radii within 5% of each other included. In 168 pairs of 1 to 10 m, 3 are over `T`, the worst 3.3 `T`, all of 5 or 10 m with radii within 1%. With axes 1e-4 to 1e-2 rad apart 27 of 100 are over `T`, the worst 37 `T` (0.4 um), where the rounding over the sine is most of it; another set of 40 had 11 over `T`, the worst 46 `T`. Thin pairs, about 1 mm in radius, can be held only at `4 T`, and have been 2.3 `T` off.
- These figures are for the default tolerance. At tolerances of 1e-8 to 1e-6 mm, 5 of 60 pairs with radii of 0.5 to 50 mm were over `T`, the worst 176 `T`, held to the surfaces alone.
- Moving both cylinders by rigid motions kept the curves of 303 pairs with axes 0.01 rad or more apart to within 0.5 `T`. Of 56 nearly parallel pairs, 55 were within 0.3 `T` and one curve moved by 3.3 `T`.
- Wide pairs that barely pass one through the other are refused: with a thinner radius from about 5 m and only a few `T` inside, a p-curve needs more samples than are allowed (9 of 40 random pairs with thinner radii of 1 to 10 m, 1 to 5 `T` inside). None of the pairs of the two points above is refused. Of 340 rims about the lowest point of a curve, with axes 0.1 to 15 degrees apart, none is, and of 70 with axes 1e-4 to 3.5e-4 rad apart 4 are, on cylinders hundreds of metres long, where the rounding is over `T`.
- It is slow: in a release build with 5 pairs at once, half of the pairs take under 0.4 s for small radii, 7 s at 1 m and 25 s at 10 m, the slowest 71 s. Nearly parallel ones take 11 s and up to 114 s, and those with radii within 5% of each other up to 88 s at 400 mm to 3 m (docs/enhancements.md).
- The limits on knots and samples also hold for the p-curves of the other curves of this crate that have no closed form.
- The single closed loop and the touching pairs are not covered.
- Revisit: if these pairs are too slow in use, or the refused wide ones are met; fit `u` and `v` as lengths from the start, and on a stall, in crates/fit/src/pcurve_fit.rs and update the tests. The second request in `fitted` (crates/intersect/src/pcurve.rs) then goes. Cheap.
- Revisit: if the booleans from P5-22 on need a proven distance to the exact curve; bound it with the certificate of the marching tasks. Internal.
- Revisit: if a caller needs to know how closely a curve was held; add a field to the result, which is a new public name.
- Revisit: if the bound forces many more knots than the fit needs, or the marching tasks bring their own certificate; change `keeps`, `off` and `strays` in crates/intersect/src/surfaces/cylinder_branches.rs. Internal and cheap.

## Sources

- docs/plan.md (P5-15) and docs/design.md, "Intersection curves".
- G. Elber and E. Cohen, "Offset Approximation Improvement by Control Points Perturbation": compares the squared distance along a spline with its target through the coefficients, and refines where it is over. https://www2.cs.utah.edu/gdc/publications/papers/elber91c.pdf
- R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5 (1988) 1-26: the product of two polynomials. https://doi.org/10.1016/0167-8396(88)90016-7
- B. Mourrain, F. Rouillier and M.-F. Roy, "The Bernstein basis and real root isolation", MSRI Publications 52, 2005, proposition 2.8 and corollary 2.11: the hull and halving.

Edit (2026-12-27): The new arcs of ADR 0432 take these curves. A vertex on one curve of a pair can be as near to two places of the other, where a spline has no single nearest parameter. Such a vertex is passed over if the nearest point of that curve, as `locate_in_face` finds it on an edge, is out of the vertex's reach; within reach it is still an error. Without this, two drums of radius 2 and 1 whose axes cross had no arcs. Rejected: asking again with a tolerance of almost nothing, as for circles and ellipses, which two places at exactly one distance still defeat; the author's own.

Edit (2026-12-26): PR #441 solves the pairs where only some rulings of the thinner meet the wider, with the same fit and tests, and gives a pair that touches the error `SingularIntersection`. `UnsupportedSurface` is left for `r < T`. The first point of the decision now holds with the larger of `T` and `64 eps` times the reach of the patches over the sine of the angle between the axes in place of `T`, so a nearly parallel pair closer to a touch than that is refused, where part 1 gave it two curves or none.
