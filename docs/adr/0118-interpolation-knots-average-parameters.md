## PR #118 — 2026-12-13

Task 31, second half.
- Interpolation knots are averages of the parameters, with the end parameters repeated once for each derivative. Rejected: knots at the data with natural or not-a-knot ends, which need a special case for each degree.
- At most `degree - 1` derivatives at an end when the knots are made here, and `degree` when they are given. Rejected: moving a knot that falls on the end, an invented rule with no user.
- A miss above 1e-12 of a column's size is an error. Rejected: trusting the rank check, which passed a cubic that misses by 1e-5; and a limit chosen by the caller, since a miss here is a numerical failure and not a fit error.
  Revisit: if real data of degree 3 to 5 trips it.
- The miss counts the rounding error of its own sum. Rejected: the plain residual, which can cancel to 0 for a curve that misses by 4e-6.
- The degree is never lowered to suit few points. Rejected: lowering it silently.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/118; crates/fit/src/interpolation.rs:12 (INTERPOLATION_RESIDUAL_MAX, 1e-12); :16 (SUM_ROUNDING); :22-25 (knots are means of parameters, ends repeated once per derivative, Piegl and Tiller, The NURBS Book, section 9.2, listed at docs/design.md:1090); :37 (degree never lowered); :57-58 (degree - 1 derivatives when knots are made here), :158-159 (degree when given); :262-296 (check_residuals counts its own rounding); crates/fit/tests/interpolation.rs:776 (cancellation case, 4e-6 miss). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/118; crates/fit/src/interpolation.rs:12 (INTERPOLATION_RESIDUAL_MAX, 1e-12); :16 (SUM_ROUNDING); :22-25 (knots are means of parameters, ends repeated once per derivative, Piegl and Tiller, The NURBS Book, section 9.2, listed at docs/design.md:1090); :37 (degree never lowered); :57-58 (degree - 1 derivatives when knots are made here), :158-159 (degree when given); :262-296 (check_residuals counts its own rounding); crates/fit/tests/interpolation.rs:776 (cancellation case, 4e-6 miss); docs/decisions/PR-118.md (a cubic missing by 1e-5 passed the rank check) and the PR body (the plain residual cancelled at a 4e-6 miss). The rejected knots at the data with natural or not-a-knot ends, moving a knot, a caller-chosen limit and lowering the degree are the author's own, no source.
