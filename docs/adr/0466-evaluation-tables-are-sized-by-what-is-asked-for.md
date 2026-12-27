# 466. Evaluation tables are sized by what is asked for

Status: accepted, 2026-12-27.

## Context

The nightly run repeats the suite ten times under a 45-minute limit, and one round had grown past what fits. Profiles showed:

- Every basis evaluation built a 26 by 26 table, whatever the degree, and `basis_functions` then kept one row of it.
- Every surface derivative cleared tables for 17 orders and 26 control points, when order 1 of a cubic is the usual request.
- The knot refinement of the fit sorted every residual for each knot, although the worst row nearly always takes the knot.
- `BandedLeastSquares::add_row` allocated a buffer for every row.

## Decision

- Working tables have a small size (degree up to 7) and the full size, chosen at run time through const generics. For surfaces the small size also needs an order below 3. For curves only the degree chooses, and the output tables keep all 17 orders. The arithmetic and its order are the same.
- `basis_functions` runs the recurrence on one row. `basis_rows` uses the same recurrence.
- The fit looks for the worst row by a scan, and sorts the rows over the tolerance only if that row has no place for a knot.
- A row is rotated in a buffer on the stack up to a band of 26, and on the heap above it.

Results are unchanged bit for bit, compared over seeded inputs against the old code.

## Rejected

- A table of the sines and cosines of the fixed angles in the ellipse's nearest point: constants would not match every maths library to the bit, and a runtime table would be global state (the author's own).
- Keeping the rotated triangle between knots in the fit: it can keep the bits, but it is a larger change to the solver. It is in enhancements.md (the author's own).
- Adding several knots a pass, or a looser volume estimate for the way-out check: both change results (the author's own).
- Changing the test profile, the number of rounds or the tests: outside this change (the author's own).

## Consequences

- CPU time of the measured test binaries fell by about a fifth, short of the third aimed at. Much of the rest is the integration in `topology`'s measures.
- A degree above 7 costs what it did before, and so does a surface derivative of order above 2.

Revisit: a caller that mostly evaluates degrees above 7, or surface derivatives of order above 2, in volume; change `SMALL_DEGREE` in `nurbs/src/shared.rs` or `SMALL_ORDERS` in `nurbs/src/surface.rs`. Cheap to reverse.

## Sources

- The NURBS Book, algorithm A2.2 and chapters 3 and 4, as already cited in the code.
- Profiles of the test binaries of this repository.