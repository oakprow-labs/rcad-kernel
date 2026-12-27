## PR #122 — 2026-12-13

Task 27, weights of any size for surface partials.
- The partials are taken again in wide numbers when the weights are further apart than 2^100 or an `f64` overflows on the way. Rejected: wide numbers always, which cost time for no gain; and `Overflow` for uneven weights, which PR #99 removed for curves.
  Revisit: the limits are shared with curves, so move them together.
- The retry covers the whole request. Rejected: choosing the arithmetic for each partial, which would mix bits across orders.
- Task 27 is complete. Constant-parameter curves, knot insertion and the record are task 28, so `SurfaceRecord::of` gives `None` for a `NurbsSurface` until then.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/122; crates/nurbs/src/surface.rs:309-341 (partials, retried in Wide numbers for the whole request); crates/nurbs/src/shared.rs:56 (FAST_RATIO_MIN, 2^100) and :208-222 (the curve counterpart); https://github.com/oakprow-labs/rcad-kernel/pull/99 (removed Overflow for uneven weights on curves); crates/records/src/lib.rs:288-290 (SurfaceRecord::of, None for a surface it does not know); docs/plan.md:401 (task 27). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/122; crates/nurbs/src/surface.rs:309-341 (partials, retried in Wide numbers for the whole request); crates/nurbs/src/shared.rs:56 (FAST_RATIO_MIN, 2^100) and :208-222 (the curve counterpart); https://github.com/oakprow-labs/rcad-kernel/pull/99 (removed Overflow for uneven weights on curves); crates/records/src/lib.rs:288-290 (SurfaceRecord::of, None for a surface it does not know); docs/plan.md:401 (task 27). The rejected wide numbers always and arithmetic chosen for each partial are the author's own, no source.
