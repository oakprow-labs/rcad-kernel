# 399. Restate the right answers for hard surfaces

Status: accepted, 2026-12-24.

## Context

The hard-input corpus for fitting (PR 140) records what each fit does beside the right answer. For two surface cases the right answer written down was wrong. For a third it was more than a fit on given knots promises. The curve cases were restated in PR 396, and the pole in PR 390. This changes tests and docs only.

## Decision

- **An uneven grid (S1): the nearest surface for the parameters it is given.** That it is the nearest is checked without the solver: what is left over is orthogonal to every product of basis functions, to 6e-15. A caller who needs a tolerance asks `approximate_surface` for one. It meets 1e-6 on the same data with 10 knots by centripetal parameters and 6 by chord length. With uniform ones it stops at 1.13e-6. Between the grid lines the surface is still off by 1.1e-3 and 6.7e-3 in `z`.
- **Two grid lines a hair apart, on given knots (S3): refused under the documented limit, with the direction named.** On the four lines of the case, at degree 2 with a knot at the first near line, an error `d` in a value on one of the two comes to `d / (4 gap)` in a control point, a closed form. So just over the limit one unit in the last place of a value of 3 comes to about 3e-4, and under it the rounding of the data would decide the surface.
- **The same lines with a tolerance (S3): within it at every point, or an error, and no promise between the points.** With a `step` between the two lines at degree 2, a control point is near `step / (4 gap)` and the surface reaches half of that, with no error. Two lines that agree can also stop the fit at degree 2, when both have a knot and there is no place beside them for another. At degree 3 they can make the surface swing, or stop the fit from gaps near 1e-7 to 1e-6 down, far above the 3.5e-13 at which the four lines are refused at degree 2. The corpus pins each of these.
- **The way round is to merge the two lines.** `approximate_surface` at degree 1 in both directions also gets past them if enough knots are allowed. A point with knots at its lines and at the lines beside them is then met exactly.
- **The tip of a cone (S4): one more knot never raises the sum of squares, and the largest miss may rise.** From the fit with seven knots each way, all 64 ways to add one more in each direction lower the sum by at least 9.7%, and all 64 raise the largest miss. The note that no budget reaches 1e-9 was wrong: 13 knots each way go through every point.
- **The docs say what a caller can do.** `least_squares_surface` says that a miss is not an error. `RANK_RATIO_MIN` says how far rounding goes just over it. `approximate_surface_control_points` says that a stop gives no fit, that asking again with `achieved` as the tolerance gives one, and that near lines are best merged first. docs/usage.md has a table of what goes wrong with hard data and what to do.
- **Every number recorded before stays.** Counts and places of knots are pins of what the crate does. The misses on them, the sums and the closed forms were worked apart from it, in exact rationals or by hand.

## Rejected

These are the author's own.

- Telling callers that `approximate_surface` gets past two near lines that agree to its tolerance. It often does, but not always. With the same heights on both lines, 2.7% of random grids with evenly spaced lines stopped at degree 2, and 0.23% of those with uneven lines at degree 3. All were met with one line instead of the two.
- Giving a fit that has no place left a knot at the nearest free one. It would meet the case that the corpus records, but it changes the code, and does nothing about a surface that swings (docs/enhancements.md).
- A public function that gives a surface's largest miss. `approximate_surface` reports it already, with where it is, and nothing in the repository would call another.
- Reporting the best fit of all steps at a stop, not the last. It changes what `achieved` means, and the curve functions would have to change too. Asking again does the same without a change.
- A lower rank limit, so that case S3 is accepted. At a gap of 1e-13 one unit in the last place of a value of 3 would come to 1.1e-3.
- A fit that corrects the parameters (docs/enhancements.md). On the data of S1, moving each line to its nearest place and fitting again takes 325 rounds to reach 1e-6. Moving everything together takes 5 steps to reach 1e-12, but puts the parameters out of order on the way. The caller's parameters would no longer be the surface's.
- Testing the closed form of S3 with a change of one unit. The fit's own rounding is as large, and gives 0 or 1.41 times the form. With 4096 units it holds to 2.4e-4.
- Taking every hard case out of the corpus once a way round it is known. A change to the fit has to show.

## Consequences

- Every case of the corpus now states its right answer and checks it. Where a method has a limit, the case pins the limit and shows the way round, or says that there is none.
- A caller who does not merge near lines can get a surface that swings far out between the points, and no error (docs/enhancements.md). On the four lines of S3, a step of 1e-3 at a gap of 1e-6 gives 125, for points between 0 and 1. Lines that agree can do it too. Of 100,000 random grids with evenly spaced lines, one stopped at degree 3 and 0.26% got a control point more than 1,000 times that of the merged fit. Uneven lines do worse there: of 100,000 grids with lines at random places, at least 0.01 apart, 0.23% stopped and 2.7% swung that far. At degree 2 fewer of them stopped, 1.2% against 2.7%. All these grids had 5 to 10 lines from 0 to 1 with whole-number heights from 0 to 3, a second line of the same height 1e-6 after one of them, and a tolerance of 1e-9.
- Asking again is not a promise of the first `achieved`. Of 24,000 random grids that stopped, 46% then took fewer knots, 49.5% gave the same fit and 4.5% stopped again, nearly always because no row over the tolerance had a place for a knot. Those were all met by asking up to three more times, at up to 5.5 times the first `achieved`. The grids had 4 to 16 points each way, at even or random parameters, with noise, a cone, a ridge, a step or a noisy smooth surface, at degrees 1 to 3 with up to 10 knots each way.
- On given knots, two lines just over the limit are accepted with no word about the size of the error (docs/enhancements.md).
- A surface that meets its tolerance can be far off between the grid lines (docs/enhancements.md, from PR 139).

Revisit: if grids with near lines reach the fit from an importer or a user; a check of the surface between the points, or the size of the error, reported with the result. It would be a further field or function, so it breaks nobody.

Revisit: if callers often fit uneven grids whose parameters they do not know; parameters corrected along with the fit, as a further function, so that it breaks nobody.

Revisit: the rank limit, if real grids have two lines just over it; `RANK_RATIO_MIN` in crates/fit/src/solver.rs. Not cheap: the curve fits share it, and a higher one refuses fits that pass today.

Revisit: what a stop reports, if callers ask again as a matter of course; `approximate` in crates/fit/src/surface_approximation.rs, and the same for curves. It changes the meaning of `achieved`.

## Sources

Line numbers are as of 533fe77.

- Earlier decisions: [PR 140](0140-fit-corpus-keeps-right-and-current-answers.md) (the corpus, and the paragraph that corrects its answers), [PR 87](0087-fit-uses-banded-qr-solver.md) (the rank check), [PR 138](0138-surface-fit-along-v-then-u.md) (the surface on given knots), [PR 139](0139-surface-knots-by-smaller-squared-residual.md) (knots by the smaller sum of squares) and [PR 390](0390-hold-a-grid-side-that-is-one-point.md) (the pole).
- docs/design.md:514 (a tolerance that is not met is an error) and :928 (known-hard numeric cases, wrong answers included).
- docs/enhancements.md:1647 ("Surface approximation makes two fits for each knot"), :1662 ("No bound on a fitted surface between the grid points"), :1672 ("Parameters from distances can fit badly") and :1685 ("Two grid lines a hair apart").
- Code: crates/fit/src/solver.rs:12 (`RANK_RATIO_MIN`), crates/fit/src/grid.rs:415 (`least_squares_surface`) and crates/fit/src/surface_approximation.rs:105 (`approximate_surface_control_points`), :124 (`approximate`) and :308 (`next_knot`).
- Tests: crates/fit/tests/corpus_hard_inputs.rs:630 and :674 (S1), :859, :886, :938, :956, :1017 and :1064 (S3), and :1139, :1183 and :1236 (S4). Old and new right answers: docs/test-changes.md.
- J. Hoschek, "Intrinsic parametrization for approximation", Computer Aided Geometric Design 5 (1988), 27-31, https://doi.org/10.1016/0167-8396(88)90017-9, for correcting parameters. Only index entries for it were seen, not the paper. The two versions measured are our own.
- The random grids, the rounds of the correction and the exact rationals were measured for this PR, outside the crate. No other kernel was consulted.
