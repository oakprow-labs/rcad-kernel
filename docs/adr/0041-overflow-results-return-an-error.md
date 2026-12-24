## PR #41 — 2026-12-12

Results too large for an f64 fail with a new `GeometryError::Overflow`, checked
where each result is made. Rejected: reusing `NonFinitePoint` or
`InvalidParameterRange`, which name the input as the problem, and returning
`Ok` with infinite coordinates. `Vector3::length` rescales only outside the
range where plain `sqrt(dot)` is exact, so ordinary lengths keep their bits.
Rejected: always rescaling, which would change ordinary results by an ulp and
cost a division.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/41; crates/geometry/src/error.rs:65 (GeometryError::Overflow); crates/geometry/src/vector.rs:82 (Vector3::length, rescales only outside the exact range) and :49-53 (finite check returning Overflow); crates/geometry/src/line.rs:56-67 (Line::between) and :92 (evaluate); crates/geometry/src/plane.rs:56 (evaluate); crates/geometry/src/curve.rs:20-23 (evaluate contract); crates/geometry/tests/shapes/overflow.rs (tests). Rejected options not cited above are the author's own, no source.
