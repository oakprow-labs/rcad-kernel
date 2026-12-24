## PR #112 — 2026-12-13

Task 26, second half.
- Unclamped curves come in through `from_unclamped`, which accepts a knot repeated any number of times at an end or outside the domain, and drops control points with no effect inside it. Rejected: refusing such knots, since ordinary unclamped input has points to drop anyway; and converting in `KnotVector::new`, which has no control points.
- An empty domain there is its own error, `EmptyDomain`. Rejected: `NotClamped`, which tells a caller of the unclamped constructor that the input isn't clamped.
- `restrict` and `from_unclamped` drop control points that don't act on the range before inserting. Rejected: inserting into the whole curve and then cutting, which fails more often for weights far apart.
- `split` inserts once and cuts two copies, so both pieces share the cut point and any weight scaling. Rejected: two calls of `restrict`, which could scale them differently.
- `WeightsTooFarApart` can come from a weight that the cut would drop. Rejected for now: checking only the weights that are kept. It needs a subnormal weight beside one above about `f64::MAX / 2^52`.
  Revisit: if a real file hits it.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/112; crates/nurbs/src/curve2.rs:79 (from_unclamped); crates/nurbs/src/error.rs:26 (EmptyDomain), :61 (WeightsTooFarApart); crates/nurbs/src/restrict.rs:13 (split inserts once, cuts two copies), :24 (restrict), :36-48 (from_unclamped, EmptyDomain on an empty domain); crates/nurbs/src/knots.rs:99-107 (KnotVector::new still returns NotClamped); crates/nurbs/src/insert.rs:170 (insert fails with WeightsTooFarApart for a subnormal weight). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/112; crates/nurbs/src/curve2.rs:79 (from_unclamped); crates/nurbs/src/error.rs:26 (EmptyDomain), :61 (WeightsTooFarApart); crates/nurbs/src/restrict.rs:13 (split inserts once, cuts two copies), :24 (restrict), :36-48 (from_unclamped, EmptyDomain on an empty domain); crates/nurbs/src/knots.rs:99-107 (KnotVector::new still returns NotClamped); crates/nurbs/src/insert.rs:170 (insert fails with WeightsTooFarApart for a subnormal weight). The rejected refusal of such knots, inserting into the whole curve, two calls of restrict and checking only the kept weights are the author's own, no source.
