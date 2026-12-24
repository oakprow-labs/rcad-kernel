## PR #90 — 2026-12-12

Fixes from a stress test of aa7f2c2: tiny weights in `point_at`, oversized solver shapes, two mutation-test gaps.
- De Boor keeps its step as written while the smallest local weight is at least 2^-500; below that, local weights are divided by their largest and each step is formed from its two weights divided by the larger (a step with both at 0 takes `beta = alpha`). Rejected: always scaling, which changed bits for ordinary weights (the hybrid matched the old code bit for bit on 814k points, weights 1e-100 to 1e100); and rejecting small weights at construction, since the curve is well defined.
  Revisit: if weights below 2^-500 matter for speed, or a test finds a curve where the two paths differ visibly at the threshold.
- `BandedLeastSquares::new` returns a new `FitError::ShapeTooLarge` when `columns * bandwidth` overflows or `try_reserve_exact` refuses either buffer. Rejected: reusing `InvalidShape`, which says zero and would hide a different fault; and a fixed size cap, which would be arbitrary.
  Revisit: if memory is over-committed so that a huge request is granted and then fails on first touch.
- The `Side::Before` first-knot guard in `span_from` cannot be reached through the public API, since `checked_derivatives` refuses that side with `SideOutOfDomain` first; it is tested inline in `knots.rs`, and the public refusal is tested in `first_knot.rs`. Rejected: removing the guard, which would leave `span_from` wrong for any later caller.
  Revisit: if `span_from` gains a caller that does not check the side.
- `RankDeficient` names the first column among tied smallest diagonals (`<`, not `<=`); documented and pinned.
  Revisit: none expected.

Edit (2026-12-12): dividing the local weights by their largest was wrong: a weight that divides to 0 can still decide the point where the largest one's basis function is 0 or tiny. PR #93 replaces it; the 2^-500 threshold and the arithmetic above it stay.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/90; crates/nurbs/src/deboor.rs:5 (2^-500 threshold), :9 (FAST_WEIGHT_MIN), :51 (switch to the scaled path), :108 (blend step); crates/fit/src/solver.rs:57-63 (checked_mul, try_reserve_exact, ShapeTooLarge); crates/fit/src/error.rs:29 (ShapeTooLarge); crates/nurbs/src/knots.rs:228 (the Before guard in span_from); crates/nurbs/src/knots.rs:208-215 (SideOutOfDomain refusal, in side_at); crates/nurbs/src/knots.rs:335-363 (inline test); crates/fit/src/solver.rs:184 (the d < min tie rule). The rejected options rest on the PR body's measurements and the author's own, no other source.
