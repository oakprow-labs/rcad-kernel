## PR #132 — 2026-12-13

Task 32, last part: shared knots.
- Sets keep their own parameters, point counts and ends, and share the knot vector; only the first and last parameters must agree, exactly. Rejected: one parameter list for all sets, since a loft's sections are not sampled at equal parameters; and the caller choosing the knots, which is what task 32 is for.
  Revisit: if lofts need the sets' domains to differ by rounding.
- The worst row is sought over all sets (ties: lowest set, then lowest row), and the budget counts a shared knot once. Knots may go to a parameter of any set. Rejected: fitting each set alone and merging the knot vectors, which gives more knots than the worst set needs and no single budget.
- A set that cannot determine a control point for a shared knot stops the whole fit with `SchoenbergWhitney`. Rejected: dropping the knot for that set, which breaks one knot vector for all.
- The starting knots are enough for the set whose end conditions need the most. Rejected: the first set's need, which fails for a later set.
- Faults inside one set carry no set index, except `DomainMismatch`. Rejected: a wrapper error with the index, which makes `FitError` larger and no longer `Copy`.
  Revisit: if loft callers cannot find the faulty set; fitting each set alone finds it.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/132; crates/fit/src/shared_knots.rs:79 (`approximate_shared_control_points`), :96 (`approximate_curves_shared`), :137 (`approximate_curves_shared_2d`); crates/fit/src/approximation.rs:259 (`worst: (set, row)`) and :320 (`DomainMismatch`); crates/fit/src/schoenberg_whitney.rs:59 (`SchoenbergWhitney`); crates/fit/src/error.rs:6-7 (`Copy` derive on `FitError`). The rejected options are the author's own, with no source.
