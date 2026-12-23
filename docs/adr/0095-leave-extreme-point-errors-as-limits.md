## PR #95 — 2026-12-12

- The three corners where `point_at` is still off at extreme weights, parameters or coordinates are recorded as limits (see enhancements.md). Rejected: forming both shares of a span from their own differences on the fast path, which changes the bits of ordinary results for an error of an ulp of the parameter; and carrying the place in the span as a wide number, for inputs far outside the model range.
  Revisit: if a real curve has weights over about 1e6 apart and is evaluated right beside a knot.
- `shape-checks` probes the end of a range as `end()` itself and clamps the fractions before it. Rejected: letting shapes accept a parameter an ulp past their domain, which would loosen an exact contract to suit a test helper.
  Revisit: if a shape's domain stops being exact at its ends.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/95; docs/enhancements.md:1333 (the three corners of the `point_at` limit); crates/nurbs/src/shared.rs:157 (`point_at`, the curve evaluation that limit covers); crates/shape-checks/src/lib.rs:116 (`at`) and :118 (it returns `range.end()` exactly at fraction 1); crates/geometry/tests/range_ends.rs:8 (`a_plane_whose_domain_end_is_rounded_past_passes`). Both rejected options (the fast-path differences and the wide-number place, and shapes accepting a parameter past their domain) have no source: the rejected options are the author's own.
