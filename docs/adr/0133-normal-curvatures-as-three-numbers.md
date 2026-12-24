## PR #133 — 2026-12-13

Task 29, first PR: normal curvatures at a point.
- The result is three numbers about a direction: along, twist and across. Rejected: mean and Gaussian curvature, which can agree when two surfaces do not; and principal curvatures, whose directions are undefined on a sphere.
- The formulas use unit partials. Rejected: the textbook `E, F, G` and `L, M, N`, which square lengths and overflow or underflow for partials an `f64` holds.
- `new` refuses only what it cannot compute. The caller applies the undefined-normal rule first. Rejected: a tolerance argument, which would be a second place for that rule.
- A second partial is dotted with the normal before it is divided by the lengths, so one near the smallest `f64` loses digits (partials of about 1e-140). Rejected: dividing first, which can overflow in the part that the dot product removes.
  Revisit: not expected at model sizes.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/133; `NormalCurvatures` at crates/geometry/src/normal_curvatures.rs:12 (the three numbers); `NormalCurvatures::new` at crates/geometry/src/normal_curvatures.rs:48 (refuses only what it cannot compute, no tolerance argument). The rejected options are the author's own, with no source.
