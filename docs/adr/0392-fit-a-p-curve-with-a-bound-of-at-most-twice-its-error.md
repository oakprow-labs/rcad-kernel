# 392. Fit a p-curve with a bound of at most twice its true error

Status: accepted, 2026-12-24.

## Context

Task S7 fits a p-curve `p` with `S(p(t))` near `C(t)` at the same `t`, and returns a bound on the 3D error (docs/plan.md, S7). The plan asks that the bound be within "a stated factor" of the true error, and leaves the factor open. This is slice 4 of 6: `fit::fit_pcurve`, on the bound of [ADR 0382](0382-bound-the-3d-error-of-a-p-curve.md). A panel worked out the rule on 2026-12-22, with ports in Python. The new public names wait for the owner's approval on this PR.

## Decision

- **The factor is 2, and it is a property of `fit_pcurve`.** The bound is at most twice the true error, with two exceptions. For a p-curve that is exact, or nearly, it is at most 8 times the allowance for rounding instead. Where the points run out, only that it is a bound is promised.
- **The bound is brought down by evaluating, not by fitting.** After each fit, intervals are cut in two until the bound over each is at most `2 (L - A)` or at most `8 A` (`<=`, both). `L` is the largest error found and `A` is `ErrorBound::allowance`, one number for the call. The same bound is judged against the request and returned.
- **Samples go where both the bound and the p-curve's own error are too large.** If the bound is over the request, an interval between samples gets another if, in a part of it, the bound is over the request (`>`), and so is `2 (l - A)` with `l` the error found there (`>`). Neither is enough alone. The bound may be over the request only because it is cut no further than `L` asks. And an edge or a map that is off by over half the request has such an error whatever the samples are, so more of them are no use once the bound there meets the request. If no part has both, each interval whose bound is over the request gets one (`>`). So there is always an interval to cut.
- **That choice cannot break the promise.** The bound is worked out from the p-curve and its samples before the request is looked at, and it holds for any samples. The request only decides which samples the next p-curve is fitted to.
- **`A` is taken off `L`.** The error found may be up to `A` more than the true one, by rounding. The panel's rule was `2 L`, which promises twice the error found.
- **Neither the 8 nor the cap on points depends on the request**, so a p-curve gets the same bound whatever was asked.
- **The cap is 65,536 points added to the samples of a fit.** The samples themselves do not count, so a large fit is not left without points. Cutting also stops at two `f64`s next to each other.
- **A fit that stops as `Stalled`, `SchoenbergWhitney` or `RankDeficient` is made again with every interval cut in two.** All three mean too few samples for the knots. `KnotBudget` is returned, since more samples do not mend it. No input was found that reaches `SchoenbergWhitney` here.
- **A p-curve that leaves the surface between samples is treated the same way.** A high degree through equally spaced samples swings out near the ends, though the map stays inside. At the limit on samples the `Geometry` error is returned. A sample itself outside the surface is the map's fault, and is returned at once.
- **The fit of `(u, v)` aims at the request over `4 (|S_u| + |S_v|)`**, with bounds on the two over the whole surface.
- **The ends of the p-curve are the map's values, bit for bit.**
- **`PcurveLimits` has `new(tolerance)` and setters, and no `Default`**, since a tolerance has no default ([PR #248](0248-sweep-error-is-measured-at-samples.md)). `new` allows a cubic with 1,000 interior knots and 10,000 samples. A wrong map then usually ends in about a second in a release build, and in a few at most, in the six kinds tried.
- **`PcurveFit::samples` counts the samples of the fit**, not the points added for the bound.

What was measured, in throwaway release builds, with the true error from a dense scan of its own:

- The plan's ellipse, radius 10, at 30, 45 and 60 degrees and requests of 1e-3, 1e-5 and 1e-7: 24 to 249 samples, a bound 1.17 to 1.99 times the true error, each in under 0.1 s. The first version's loop with the bound of ADR 0382 gave 2.7 to 21.5 times.
- A circle of radius 10 on a revolved spline, for a cone and a dome, 9 turns of 1 to 4 arcs and requests of 1e-3, 1e-5, 1e-6 and 1e-7: all 72 met, one with 2,079 samples and the others with at most 435. The first version's loop failed 22 of them, 20 as `Stalled`.
- A level circle of radius 10 on its cylinder, as a spline of two arcs of 1.5 radians with the second 1.25 times slower: 201 samples at 1e-5 and 190 at 1e-6.
- The ellipse at 45 degrees with its edge, or its map, off by 0.5 to 0.95 of the request, for requests of 1e-3 to 1e-6: all met, with 34 to 515 samples.
- 6,000 random fits of ellipses and of arcs with corners and jumps in speed on cylinders, circles on revolved splines with even and uneven arcs, and flat splines with corners. In two of five the edge or the map was off, by up to the whole request. 4,055 were met. The bound was never under the true error. It was at most twice it in all but the two exceptions: 78 nearly exact p-curves, and 7 where the points ran out beside a corner or a jump in speed.

## Rejected

From the panel of 2026-12-22:

- A factor of 50. The first version came to 10 to 39 times the true error, and a caller stores the bound as the edge's tolerance.
- A closer target for the fit alone. It lowers the true error and the bound together, and says nothing of their ratio.
- Bringing the bound down only once a fit has met the request. A loose bound then asks for samples that the fit does not need.
- A floor tied to the request. The same p-curve would get another bound for another request.
- The bound from the third derivative, of the first version. It falls 8 times for each doubling of the points, and that of ADR 0382 falls 16 times.
- The exact composition `S(p(t))` in Bernstein form. Its degree is the product of the two, and it covers splines only.

The rest are the author's own:

- More samples for every interval whose bound is over the request, the panel's rule and the first one here. The bound is cut only to `2 (L - A)`, so with one bad place nearly every interval is over. The two arcs above took 5,140 samples at 1e-5, and were refused at 1e-6 with 8,219. Of the 6,000 random fits it met 3,859. The rule chosen meets 205 more and refuses 9 that it met, all with an edge or a map that is off, and eight of them as `ToleranceNotMet`: which fits stall depends on the samples.
- More samples for every interval whose own error is too large, whatever its bound, the second rule here. Where the edge or the map is off by over half the request, that is so in every round. The ellipse at 45 degrees with its edge off by 0.8 of a request of 1e-3 was refused with 9,380 samples, and is met with 63. Of the 6,000 fits it met 3,759. The rule chosen meets 318 more and refuses 22 that it met. Of the 1,242 that are off by over half the request it met 416, and the rule chosen 709.
- Where no part has both, more samples for each interval that has either. The circle that takes 2,079 samples then takes 553, but of 1,920 of those fits it met 12 fewer.
- More samples for the neighbours of such an interval too. Of 960 of those fits it met 14 fewer.
- Cutting the bound further until it meets the request, where the error found does. Of the 6,000 fits it met 114 more and lost none. The same p-curve would then get another bound for another request, which the panel's rule avoids. It is the recommended option in docs/enhancements.md.
- `2 L` without taking off the allowance. Near the floor the bound could then be a little over twice the true error.
- A cap on all points, samples included. A fit with many samples would have none left for its bound.
- Returning `Geometry` at once when the p-curve leaves the surface between samples. Fits of degree 12 failed on maps that never leave it.
- Evaluating the curve at the first samples, and checking the map's points, before the fit. `approximate_curve_2d` returns the same error for a point that is not finite.
- No limits in `PcurveLimits::new`. A wrong map would run until memory is out.
- A field in `PcurveFit` that says whether the factor of 2 was kept. No caller needs it yet.
- Clamping a p-curve that is outside the surface's domain by rounding. The next slice does it with its own tests.

## Consequences

- An edge along a join of its surface does not get the factor of 2, since the bound is of first order there. For a profile about 5 mm long it stops at 1.4e-4 mm.
- A tight request on an edge with a corner or a jump in speed is often refused, or met with a bound over twice the true error, since the points run out (docs/enhancements.md, with the shares measured).
- A spline with uneven weights and one span far shorter than the others can run out of points too, since the bounds on its derivatives are far too large (docs/enhancements.md).
- An edge on the boundary of the surface's domain, or one that only touches it, is often refused by an ulp, until the next slice.
- Without a map the error is `NoParameterMap` on every surface, until slice 6 adds planes and cylinders.
- A request between once and twice the distance that the edge or its map is off is the hard case for the choice of samples: no sample brings the error down, so the bound has to come within what is left. Smooth edges mostly just take more samples there. Of cubics over breaks 206 of 328 were met at 0.5 to 0.9 of the request, against 1,016 of 1,116 of those that are not off, both for requests over 1e-6 of the size.
- Fits of degree 4 to 10 over breaks mostly end in `ToleranceNotMet` at the default limits: 717 of 1,031 random ones.
- Each round fits from scratch. The slowest random case took under a minute.

Revisit: if edges along joins need a tight bound; use the smoothness that the surface has there (docs/enhancements.md). A case in `ErrorBound::interval`. Cheap.

Revisit: if edges that are off by over half their tolerance are refused in real models; go on cutting the bound until it meets the request (docs/enhancements.md). One loop in `pcurve_fit.rs`. Cheap, but the bound of a p-curve then depends on the request.

Revisit: if the time of a fit matters; start each round from the knots of the last (docs/enhancements.md). It needs `approximate_curve_2d` to take its first knots. Nothing public has to change. Cheap.

Revisit: if fits over breaks are refused in real models; repeat the knots there, or limit the fourth derivative for each span of the p-curve (docs/enhancements.md). The first is a setter on `PcurveLimits` for the breaks of the map, which breaks nobody. The second is inside `ErrorBound`.

Revisit: if a caller needs to know that the factor of 2 was not kept; a field on `PcurveFit`, which is `#[non_exhaustive]`. Cheap.

Revisit: if the default limits are wrong for real edges; the numbers in `PcurveLimits::new`. Few lines, but it changes the results of callers that rely on them. The factor itself can be lowered later, but not raised without breaking the promise.

## Sources

Line numbers are as of 4a82054.

- docs/plan.md:782 (S7).
- docs/enhancements.md: "The bound on a p-curve's error is of first order beside a break of the surface", "A p-curve along the edge of its surface's domain is often refused", "A p-curve fit starts again from scratch in each round", "A p-curve fit needs many samples where the edge or its map is not smooth", "A tolerance less than twice the distance that an edge is off is hard for a p-curve fit" and "A p-curve fit aims at one distance for both coordinates".
- Code: crates/fit/src/pcurve_fit.rs:12-22 (the constants), :46 (`PcurveLimits::new`), :185 (`fit_pcurve`), :277 (`wants_samples`), :299 (`too_far`), :312 (`halved`), :332 (`cut_until_close`), :362 (`is_close`); crates/fit/src/pcurve_bound.rs:254 (`each_interval`), :275 (`halves`), :309 (`interval`); crates/fit/src/error.rs:154 and :158.
- Tests: crates/fit/tests/pcurve_fit.rs and pcurve_fit_boundaries.rs.
- Earlier decisions: [ADR 0123](0123-angle-map-for-circle-splines.md), [ADR 0248](0248-sweep-error-is-measured-at-samples.md), [ADR 0380](0380-derivative-bounds-of-spline-curves.md), [ADR 0381](0381-derivative-bounds-of-spline-surfaces.md) and [ADR 0382](0382-bound-the-3d-error-of-a-p-curve.md).
- The first version: branch `gpullela/pcurve-at-parameter`, commits [17cc150](https://github.com/oakprow-labs/rcad-kernel/commit/17cc150b1eb1dd1b973e45a7b957dabfc1738644) and [42fb9b2](https://github.com/oakprow-labs/rcad-kernel/commit/42fb9b262880f35208107ee6db4e6ae8529e7ef9).
- The stopping rule is our own. S. Chevillard, J. Harrison, M. Joldes, C. Lauter, "Efficient and accurate computation of upper bounds of approximation errors", 2011, https://www.cl.cam.ac.uk/~jrh13/papers/approx.pdf, supports only the idea of a bound with a guaranteed relative factor.
- For the higher-order remainder of the bound: K. Hormann, C. Yap, Y. S. Zhang, "Range Functions of Any Convergence Order and their Amortized Complexity Analysis", 2023, https://par.nsf.gov/servlets/purl/10557073; and C. de Boor's notes on spline errors, https://ftp1.cs.wisc.edu/Approx/splerr.pdf.
- No other kernel's code was read.

Edit (2026-12-24): PR #393 lifts two limits given above. A p-curve along the edge of the surface's domain, or touching it, is now held inside, and a sample that is outside by rounding only is no longer an error at once. The entry "A p-curve along the edge of its surface's domain is often refused" in docs/enhancements.md is replaced by "A fitted p-curve is held inside its surface's domain only where the check samples it".

Edit (2026-12-25): PR #PRNUM lifts a limit given above. Without a map, `fit_pcurve` now works out `(u, v)` itself on a plane and on a cylinder. `NoParameterMap` is left for a spline surface.
