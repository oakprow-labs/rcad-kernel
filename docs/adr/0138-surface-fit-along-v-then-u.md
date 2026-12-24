## PR #138 — 2026-12-13

Task 33, second part: the least-squares surface on given knots.
- The fit is every line along `v`, then every column of the result along `u`, which is the exact minimiser of the whole problem, since its matrix is a Kronecker product. Rejected: one system over all control points, which needs a new solver for the same answer.
- All boundaries are free. Rejected: fixed corners or boundary curves, since the minimiser with them does not split into two directions, and plan.md asks for none.
  Revisit: if phase 4 needs a fitted surface to meet its neighbours at an edge.
- No separate function to interpolate a grid. Rejected: one that chooses the knots too. This function with as many parameters as control points interpolates.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/138; crates/fit/src/grid.rs:212 (Kronecker product doc) and grid.rs:235 `least_squares_surface_control_points`, which calls `least_squares_control_points` at grid.rs:253 (defined at crates/fit/src/least_squares.rs:92); crates/fit/src/grid.rs:284 `least_squares_surface`; docs/plan.md:479 (task 33, a least-squares surface for given knots). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/138; crates/fit/src/grid.rs:212 (Kronecker product doc) and grid.rs:235 `least_squares_surface_control_points`, which calls `least_squares_control_points` at grid.rs:253 (defined at crates/fit/src/least_squares.rs:92); crates/fit/src/grid.rs:284 `least_squares_surface`; docs/plan.md:479 (task 33, a least-squares surface for given knots); PR body (the whole system solved at once in exact arithmetic agrees within 1e-13). The rejected separate function that interpolates a grid and chooses the knots is the author's own, no source.

Edit (2026-12-24): PR #PRNUM. "The minimiser with them does not split into two directions" is true of corners held alone, and of boundary curves that are not known yet. A whole side held at known control points does split: its part moves to the right-hand side, and what is left is still a Kronecker product. A side that is one point is such a case, and `least_squares_surface` now holds it. `least_squares_surface_control_points` still leaves all boundaries free.
