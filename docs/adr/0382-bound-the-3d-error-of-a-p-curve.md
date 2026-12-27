# 382. Bound the 3D error of a p-curve between its samples

Status: accepted, 2026-12-24.

## Context

Task S7 fits a p-curve `p` with `S(p(t))` near `C(t)` at the same `t`, and has to return a bound on the 3D error, not the largest sampled error (docs/plan.md, S7). This is slice 3 of 6: the bound itself, `fit::pcurve_error_bound`, and the errors that `FitError` needs for it. The fit comes in slice 4. The new public names wait for the owner's approval on this PR.

## Decision

- **The bound is in `fit`**, as the plan says. It returns the error, and the caller stores it.
- **Between samples `h` apart it adds `h^2/8 (max|e''| + h^2/8 M4)`**, with `e = S(p(t)) - C(t)`. This is the plan's `h^2/8` times a bound on the second derivative, with that bound got by using the same step again on `e''`. `M4` bounds the fourth derivative, by the chain rule from bounds on the shapes. Taking the interpolation remainder again on the derivative inside it is the recursive scheme of Hormann, Yap and Zhang, section 3, which does it with cubic Hermite interpolants.
- **`u` and `v` are bounded apart** in the chain rule.
- **Beside a break of the surface the bound is of first order:** `max|e| + h/2 M1`, for an interval whose `(u, v)` box holds a break, its limits included (`<=`).
- **The allowance for rounding is `32 * EPSILON` times the terms that a point is added up from**, the largest over the domain: the frame's origin or the centre, the radius, a line's parameter, a spline's farthest control point, and `u` and `v` times the surface's speed in each.
- **A spline that takes more than 16 steps to evaluate is allowed `2 * EPSILON` for each step instead.** A curve or a p-curve takes as many steps of de Boor's algorithm as its degree, and a surface as many as its two degrees together. A step that blends equal points rounds by at most `3/2 EPSILON` of their size.
- **Each step of a spline is also allowed `2 * EPSILON` times the diagonal of the box of its control points, times the ratio of its largest weight to its smallest.** The step gets `alpha`, the place of `t` between two knots, wrong by up to `5/4 EPSILON`, and `1 - alpha` keeps that error whole. Near the end of a span this moves the point by the distance between the two points that are blended, times up to the ratio.
  - On an isoline of a surface nothing else in the bound covers it, since there need be no fourth derivative, and one interval is enough to see it. Without this term the exact error was 11.4 times the bound on a bilinear patch with weights of 1000 to 1. It is now 0.15 of it, and the case is kept as a test with 100 to 1 and 10,000 to 1.
  - It goes with the spline's own size, so the distance from the origin does not raise it.
- **The factors are chosen, not proved.** What was measured, in throwaway runs over degrees 1 to 25, against arithmetic of about 32 digits:
  - Shapes that stand still, where the bound is the allowance alone, cost up to one `EPSILON` for each step. Against 32 for every shape, a curve of degree 25 alone used 39% of the allowance. With a patch of degrees 25 and 25 as well it went over, at 1.17 times the bound. With the steps counted that case is at 0.50, and it is kept as a test.
  - Isolines of patches with weights of up to 1e6 to 1, over 1 to 8 intervals, with a curve that is exact to rounding: the exact error was at most 0.41 of the bound. This was a search that climbs towards the worst case, over some 9 million patches. With the curve pushed off as well, by up to 1e-7 of the patch, rounding used at most 0.33 of the allowance, over some 19 million.
  - One curve described twice, the second time with knots inserted, and so many samples that only the allowance is left: the error that an evaluation in `f64` finds was at most 0.49 of it. This was the same kind of search, over some 8 million curves with ratios of up to 1e6. One curve alone used up to 0.57 of its own part. The bound itself, with 4,194,304 intervals on a cubic with a ratio of 189, was 3.4 times the error found.
- **Analytic shapes are found through `as_any` inside `fit`**, as `closed_form_pcurve` (PR #252) and `place_loops` (PR #321) do. A cone, a sphere or a torus is refused by name.
- **`FitError` is `#[non_exhaustive]`, in the same change as its new errors**, so that later ones break nobody. `NoParameterMap` and `PcurveBoundNotMet` come with the fit that returns them, in slice 4.
- **Faults are returned in the order they are met along the domain.** An overflow between two samples comes before a sample further on that cannot be evaluated.

## Rejected

- `topology` as the place for it, which would then depend on the solver (docs/plan.md, S7).
- The largest sampled error, an underestimate exactly when the fit is bad (docs/plan.md, S7).
- `e''` at the ends plus `h/2` times a bound on `|e'''|`. This was the first version of the task, on the branch `gpullela/pcurve-at-parameter`. It falls by 8 for each doubling, and left the bound 10 to 39 times over the true error.
- `|S| + |C|` at the sample as the size that the allowance goes with, also from the first version. It is too small when a shape near the origin is described from far away. The tests in `crates/fit/tests/pcurve_rounding.rs` fail with it.

The rest are the author's own.

- A bound on `|e''|` from the shapes alone. It ignores that `(S∘p)''` and `C''` cancel, so it stays near `h^2/8` times their sum even for an exact p-curve.
- One bound on `|p^(k)|` for both `u` and `v`. On a cylinder it multiplies `S_uuuu` by the fourth power of the speed of `v`.
- Refusing surfaces with breaks. A revolved spline has one at each arc join (PR #123).
- Finding where the p-curve crosses a break, and splitting there. It needs the roots of the p-curve against the break.
- `32 * EPSILON` for every shape. It is too small once the degrees add up to more than about 64, as measured above.
- `64 * EPSILON` for every shape. It would cover those too, and double the allowance of every plane, cylinder and low-degree spline for nothing.
- Leaving the weights out of the allowance, and stating that as a limit. This branch did that first. The exact error then goes over the bound, by more the further the weights are apart: about 3e-10 mm at 1e6 to 1, on a patch of 1 mm.
- The ratio of the weights times the distance from the origin. It allows too much far away, because this rounding goes with the spline's own size: a cubic with weights 30 to 1 would get 5.6 times the allowance wherever it is.
- Counting only what the ratio is above 1, which would leave splines with equal weights as they were. Their shares round too: in the search above, one of degree 19 came to 0.85 of the allowance.
- Mending de Boor's step here, so that the weights no longer matter. It changes the last bits of the splines' points for every caller, so it needs its own PR.
- The values of `u` and `v` at each sample for the allowance. `p(t)` is an average of control points that can be far larger than it.
- Adding `|t|` times the curve's speed to the allowance for every curve. `t` is given exactly and only a line multiplies by it. On a spline with knots near 1e6 it would add about 1e-7 mm for nothing.
- A method on `geometry::Curve` and `Surface` for the bounds. It changes two public traits for one caller.
- A new error type for p-curves, which every caller of the fit would have to join with `FitError`.
- Evaluating every sample before judging an interval, so that `Geometry` always came before `Overflow`. It is a second pass, or a list of samples to keep, for the order of two errors.

## Consequences

- A `match` on `FitError` outside `fit` needs a wildcard arm. Taking a variant away or renaming one later still breaks callers, so that is not cheap to reverse.
- For an exact p-curve the bound falls 16 times for each doubling of the samples. Along a break of the surface it only halves.
- On shapes described from 1e6 mm away the bound is not under about 1e-8 mm.
- With weights far apart the bound is not small either: for a bicubic patch of 100 mm by 100 mm, not under about 4e-10 mm at 1000 to 1, or 4e-7 mm at 1e6 to 1 (docs/enhancements.md).
- The bound is for `p(t)` inside the surface's domain, which is checked at the samples only (docs/enhancements.md).

Revisit: if the number of samples matters; a cubic through the ends and slopes has `h^4/384` for `h^4/64` (docs/enhancements.md). One function, `ErrorBound::interval`. Cheap.

Revisit: when an edge along a join of its surface needs a tight bound; use the smoothness that the surface has there (docs/enhancements.md). A case in `ErrorBound::interval`. Cheap.

Revisit: if an edge fails for the allowance alone, or a spline is found that rounds by more than it; the constants `ROUNDING` and `STEPS` in `crates/fit/src/pcurve_bound.rs`. Cheap.

Revisit: if weights far apart keep a bound above what is asked for; form both shares of de Boor's step from their own differences, in `crates/nurbs/src/deboor.rs`, and take the ratio out of `added_up` (docs/enhancements.md). A few lines, but it changes the last bits of points.

Revisit: when a p-curve is fitted on a cone, a sphere or a torus; an arm each in `surface_bounds` (docs/enhancements.md). Adding one breaks nobody.

## Sources

Line numbers are as of 87824d1.

- docs/plan.md:782 (S7).
- docs/enhancements.md: "Uneven weights raise the allowance for rounding in a p-curve's bound" and "Points at extreme weights, parameters and coordinates".
- Code: crates/fit/src/pcurve_bound.rs:32 (`ROUNDING`), :38 (`STEPS`), :62 (`added_up`), :79 (`curve_bounds`), :102 (`surface_bounds`), :135 (`coordinate_bounds`), :147 (`fourth_derivative`), :236 (`over`, the order of the faults), :278 (`interval`), :411 (`pcurve_error_bound`); crates/fit/src/error.rs:8 and :137-151; crates/nurbs/src/bounds.rs:141 and :285 (`derivative_bounds` of a surface and of a curve); crates/nurbs/src/deboor.rs:95 (`run`, the steps that round) and :71 (`blend`, where `1 - alpha` loses digits).
- Tests: crates/fit/tests/pcurve_bound.rs, pcurve_boundaries.rs and pcurve_rounding.rs.
- Earlier decisions: [PR #123](0123-angle-map-for-circle-splines.md), [PR #252](0252-closed-form-pcurves-in-geometry.md) and [PR #321](0321-seam-placement-lives-in-geometry.md).
- The first version: branch `gpullela/pcurve-at-parameter`, commit [a0e6b55](https://github.com/oakprow-labs/rcad-kernel/commit/a0e6b55a6bcc2ed0b893a15893679ed225af5db8).
- K. Hormann, C. Yap, Y. S. Zhang, "Range Functions of Any Convergence Order and their Amortized Complexity Analysis", 2023, https://par.nsf.gov/servlets/purl/10557073.
- No other kernel's code was read.
