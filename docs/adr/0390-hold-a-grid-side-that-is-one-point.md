# 390. Hold a grid side that is one point

Status: accepted, 2026-12-24.

## Context

A grid of points can have a side that is one point, such as the pole of a sphere. `least_squares_surface` left every boundary free, so the control points of that side came out a little apart. On three quarters of a hemisphere they differed by 1.8e-3 and the surface ran just past the pole, so the normal there was defined and pointed into the sphere. Case S2 of the fitting corpus recorded this as a wrong answer, and docs/enhancements.md listed holding the side as an option. docs/design.md calls such sides a first-class case. No task in docs/plan.md covers it; it follows from task 33.

## Decision

- **`least_squares_surface` and `approximate_surface` hold any side of the grid that is one point to rounding.** Every control point of that side is that point, bit for bit.
- **Which points are on a side.** Those on the lines whose parameter is exactly an end of the direction's domain. A side with no line there is free.
- **When they are one point.** Every one differs from the first by at most 16 EPSILON times the largest absolute coordinate of the grid, in each coordinate (`<=`). Equal points always count, also where that product underflows to 0. At 1e6 mm from the origin the limit is 3.6e-9 mm, far under the default linear tolerance of 1e-5 mm.
- **The size is that of the whole grid, not of the pole.** A pole at the origin is spread by about as much as its own coordinates, so a share of those would hold nothing.
- **Why 16.** Rounding spreads a pole in proportion to the largest number it was worked out from. Of 60,000 random sphere caps, turned and moved up to four times, 52,109 had no number on the way over 8 times the grid's largest coordinate, and their poles were spread by at most 9.3 EPSILON of that coordinate. Between 8 and 16 times, 3 of 2454 were spread by more than 16, at worst by 22.
- **The side is found by a limit, not by a mark.** docs/design.md:421 says collapsed boundaries are "marked explicitly rather than being discovered by numerical accident". A grid of points has no place for a mark, and the fit makes a surface, not a face. So the limit is fixed, documented and only wide enough for rounding, and a side that passes it is exactly one point afterwards. The mark that docs/design.md describes, on the corner of a loop, is still for whoever builds a face on the surface.
- **Sides that meet share one point:** that of the start of `u`, or else of its end. They share a corner of the grid, so they are one point already, and one set of bits gives each corner of the net one value, also for 0.0 and -0.0.
- **The functions for rows of numbers hold nothing.** `least_squares_surface_control_points` and `approximate_surface_control_points` give the bits they gave before.
- **The result is still the exact minimiser.** The control points of a held side are known, so their part moves to the right-hand side. What is left has the free columns of the two directions' matrices as a Kronecker product, so a pass along `v` and one along `u` solve it. Solved whole in exact rationals, a 9 by 7 grid agrees to 5e-16.
- **The check for Schoenberg-Whitney still asks for every basis function.** A held side has a line at the end of the domain, where only its own function is non-zero, so the answer and the error are the same as for the free functions alone.

## Rejected

All are the author's own unless a source is named.

- Holding a side only if its points are exactly equal. A pole computed with `cos(pi / 2)` is off by 6e-17 and would keep its inward normal.
- The model's linear tolerance as the limit. How closely a fit follows its data and when two points coincide are kept apart (ADR 0087), and `fit` would need a dependency that docs/design.md does not list for it.
- A separate function that collapses such sides before the fit, or an option to hold them. An option is the nearest thing to the explicit mark of docs/design.md, but the caller has to know and remember, and the surface is wrong without it.
- Holding a side of equal rows too. A row need not be a point: the level edge of a height field is not one.
- Saying in the result which sides were held. No caller asks for it, and adding a field to `SurfaceApproximation` breaks callers that build it.
- Asking the Schoenberg-Whitney check only for the free functions. It gives the same answer with more code.

## Consequences

- Corpus case S2 changes: the side is kept, the normal beside it points out, and the largest miss goes from 3.5531225934755425e-2 to 3.5600316560898855e-2. With three knots along `u` it is 5.199974971803874e-3, so it is the single knot that causes the miss and not the pole.
- Holding a side can make the largest miss larger, up to 1.45 times on 3000 random caps on the same knots, so `approximate_surface` can take more knots. Of 3000 random caps with up to 40 knots each way, 2978 met their tolerance before: 152 now take more control points, 92 fewer, and 3 no longer meet it. With 2 to 12 and 1 to 8 knots allowed, 1650 of another 3000 met it before: 59 take more, 21 fewer and 13 no longer meet it, and 8 that failed now pass.
- `approximate_surface` never meets a tolerance smaller than the rounding that separates the points of a held side, since every fit has that miss. A free fit can. On a cap of 17 by 13 points whose pole is spread by just under 16 EPSILON, a tolerance of 10 EPSILON now ends in `SurfaceToleranceNotMet`.
- A grid that was worked out from numbers ten or more times as large as its own coordinates, as when it was moved far out and back, can have a pole that rounding spread past the limit. It is then free, as before (docs/enhancements.md).
- The rank check looks at the free control points only. Very near its limit of 1e-12 it can accept parameters that the free fit refuses, also with one line at the pole, or refuse ones that it accepts, if the side is at the start of a direction.
- The surface is not smooth at the pole (docs/enhancements.md). Beside it the normal tilts by 1.50 degrees on a cap of 33 by 17 clean points with no knots, and by 1.36 with three or more along the side. Knots in the direction that runs into the pole bring that down, to 0.035 with three. With noise of up to 1e-3 in the points they do not help: one leaves the median tilt at 1.7 degrees and raises the high values, and three bring the median to 4.0. Beside the tip of a cone the normal turns with the cone, which is right.
- `fit` does not mark a collapsed side or say that it held one.

Revisit: the limit, if a caller has poles spread by more than rounding; a helper in a crate that knows the linear tolerance, or a wider `ONE_POINT_SPREAD` in crates/fit/src/grid.rs. Widening it changes results for grids near the limit. No longer holding sides would break callers that rely on the pole.

Revisit: a smooth pole, if the tilt beside it matters to a caller; the next row of control points would be held in one plane, which needs a solver that does not split into two directions.

## Sources

Lines are as of e3fab46.

- docs/design.md:418-421 (degenerate boundaries, and that they are marked explicitly), 508-509 (fitting has its own tolerance type) and 852-853 (what `fit` depends on).
- [PR 138](0138-surface-fit-along-v-then-u.md): the fit along `v`, then `u`. [PR 140](0140-fit-corpus-keeps-right-and-current-answers.md): the corpus. [PR 87](0087-fit-uses-banded-qr-solver.md): `FitTolerance` is its own type, and the rank check.
- crates/fit/src/grid.rs:267 (`ONE_POINT_SPREAD`), 291 (`HeldSides::of_points`), 339 (`fit_net`) and 410 (`least_squares_surface`); crates/fit/src/surface_approximation.rs:115 (`approximate`); crates/fit/src/least_squares.rs:25 (a fixed end control point is its position, bit for bit).
- Tests: crates/fit/tests/grid_pole.rs and crates/fit/tests/corpus_hard_inputs.rs:313 and 367 (case S2).
- Speleers and Toshniwal, "A general class of C1 smooth rational splines: Application to construction of exact ellipses and ellipsoids", 2020, https://arxiv.org/abs/2012.03229: smooth splines at a polar singularity, for the second `Revisit`. Only the abstract was read.
- The random caps, the spread of their poles, the exact rationals and the tilts, with and without noise, were measured for this PR, outside the crate. No other kernel was consulted.
