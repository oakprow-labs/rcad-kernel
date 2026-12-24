## PR #147 — 2026-12-13

P4-2, moving the start.
- The domain is kept. Rejected: `[start, start + (b - a)]`, which can pass `MAX_KNOT` and would not share a parameter with an unmoved p-curve.
- Closed means the end points are within the linear tolerance. Rejected: exact equality, which refuses imported closed curves whose ends differ by rounding.
- A zero tangent at an end is `UndefinedTangent`, not a crease. Rejected: calling it a crease, a cause that is not true.
- A start at an end of the domain returns a copy. Rejected: an error, which would fail a loop over a ring's vertices at the one that is already the start.
- The old start stays a knot of multiplicity `degree`. Rejected: removing it where the curve is smooth, which needs P4-3 and its own tolerance.
- End tangents are differences of control points. Rejected: derivatives, which can overflow or round where the direction is fine.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/147; crates/nurbs/src/with_start.rs:66 `with_start` (domain kept); with_start.rs:82 `first.meet` (closed within the linear tolerance); with_start.rs:33 `UndefinedTangent` and :51-54 `Crease`; with_start.rs:117-120 (old start kept as a knot of multiplicity `degree`, exact copy at a domain end); crates/nurbs/src/knots.rs:17 `MAX_KNOT`; crates/nurbs/src/error.rs:84, 87, 91 (`NotClosed`, `UndefinedTangent`, `Crease`). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/147; crates/nurbs/src/with_start.rs:66 `with_start` (domain kept); crates/nurbs/src/with_start.rs:82 `first.meet` (closed within the linear tolerance); crates/nurbs/src/with_start.rs:33 `UndefinedTangent` and crates/nurbs/src/with_start.rs:51-54 `Crease`; crates/nurbs/src/with_start.rs:117-120 (old start kept as a knot of multiplicity `degree`, exact copy at a domain end); crates/nurbs/src/knots.rs:17 `MAX_KNOT`; crates/nurbs/src/error.rs:84, 87, 91 (`NotClosed`, `UndefinedTangent`, `Crease`); docs/plan.md:1361 (P4-3, knot removal, where removing the old start belongs). The rejected domain shift, exact closure test, crease naming, error at a domain end and derivative-based tangents are the author's own, no source.
