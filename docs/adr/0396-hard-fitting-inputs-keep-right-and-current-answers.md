# 396. Restate the right answers for hard curves

Status: accepted, 2026-12-24.

## Context

The hard-input corpus for fitting (PR 140) records what each fit does beside the right answer. For four curve cases the right answer written down was wrong, or more than was asked for. A curve that stays near its points now exists, `interpolate_curve_local` (PR 389), so the answers for uneven points and the hairpin can be checked. This changes tests and docs only.

## Decision

- **Uneven points and the hairpin (C1, C3): between two neighbours the curve only moves forward, and stays within a quarter of their distance from the line between them.** The old answer was the range of the points. At the tip of the hairpin that range makes `x` greatest and `y` least at one place, so both derivatives are 0 and the curve stops.
- **Points a hair apart (C2): the caller merges points closer than the model's tolerance before the fit.** The direction from one to the other is noise, and a curve through both has to follow it or nearly stop. The corpus records a second point along, across and back along the way, and one on a circle.
- **The corner (C3): within the tolerance at every point, which is what is asked for.** A caller who wants the corner itself fits each side with the corner as a fixed end, and joins the two.
- **Every number recorded before stays,** as a pin of documented behaviour.
- **Each new number says where it comes from:** a closed form worked by hand, or worked apart from the crate in 50-digit decimals or exact rationals.
- **Extremes and speeds are looked for in every step between points, and again close beside each point.** 20001 even places give a dip of 2.3e-11 where it is 3.5e-10, beside a gap of 1e-9.

## Rejected

Apart from the two with a source below, these are the author's own.

- Calling C2 solved by the local curve, because the pair in the corpus happens to lie along the way. With the second point to one side the curve bends by a quarter of the step before it.
- Keeping the range of the points as the right answer. A monotone cubic on each coordinate stays in it (Fritsch and Carlson, 1980), but it depends on the axes and stops at the hairpin.
- Finding corners in the data and repeating a knot there. It needs a rule for what a corner is (docs/enhancements.md, from PR 130), and would move the fits of p-curves.
- Merging near points inside `fit`. It does not know the model's tolerance, and the caller's parameters and indices would no longer match.
- Random directions for the doubled point on the circle. Evenly spread ones can be worked again apart from the crate.
- Dropping the smooth curve's numbers now that another curve does better. Lofts use the smooth curve, and a change to it has to show.

## Consequences

- The smooth curve still bulges between very uneven points. Its docs say so now, and no longer say that a small exponent prevents it.
- By chord length the smooth curve keeps the new promise on the first set of points, and breaks it once one point is raised by 1e-4.
- Nothing reports two points a hair apart, short of equal points or parameters too close for the solver.

Revisit: if callers keep meeting near repeats; add an option that drops them and returns the indices kept (docs/enhancements.md, "Two points a hair apart bend a curve"). An addition, so it breaks nobody.

Revisit: if corners have to be fitted without the caller knowing where they are; a repeated knot at a corner that is found, in `place_for` of crates/fit/src/approximation.rs. Not cheap: it moves existing fits.

Revisit: if the smooth curve itself changes; the pins in the corpus then change with a reason in docs/test-changes.md, and every loft moves.

## Sources

Line numbers are as of 09b84ca.

- Earlier decisions: [PR 140](0140-fit-corpus-keeps-right-and-current-answers.md) (the corpus, and the paragraph that corrects its answers), [PR 130](0130-knot-placement-in-worst-span.md) (where knots go), [PR 131](0131-sag-bound-against-data-chords.md) (the bound between points) and [PR 389](0389-a-local-curve-from-three-point-tangents-limited-at-sharp.md) (the local curve).
- docs/design.md:928 (known-hard numeric cases, wrong answers included).
- docs/enhancements.md:1535 ("Two points a hair apart bend a curve") and :1583 ("Approximation adds one knot at a time, at data parameters only").
- Code: crates/fit/src/local_interpolation.rs:41 (`interpolate_curve_local`) and :108 (`inner_tangent`), crates/fit/src/interpolation.rs:208, crates/fit/src/approximation.rs:118, crates/fit/src/parameters.rs:12, crates/fit/src/sag.rs:34 (`curve_sag_bound`), crates/nurbs/src/join.rs:172 (`NurbsCurve::join`).
- Tests: crates/fit/tests/corpus_hard_inputs.rs:58-580, and crates/fit/tests/local_interpolation.rs:70 (`assert_promises`).
- F. N. Fritsch and R. E. Carlson, "Monotone Piecewise Cubic Interpolation", SIAM Journal on Numerical Analysis 17 (1980), 238-246, https://doi.org/10.1137/0717021.
- No other kernel's code was read.
