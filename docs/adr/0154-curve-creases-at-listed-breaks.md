## PR #154 — 2026-12-13

P4-5, curves.
- `>=` is a crease, `<` smooth. Rejected: `Tolerance::is_parallel`, which calls a full reversal parallel.
- The angle is `atan2(|a x b|, a . b)` on unit vectors. Rejected: `acos` of the dot product, which gives 0 for 1e-11 and pi for pi - 1e-11.
- Only listed breaks are tested; a cusp inside one polynomial piece is not found, and a knot put at the cusp makes it a break. Rejected: sampling inside spans, which has no stopping rule.
- The crease angle is a plain `f64` in `(0, pi]`. Rejected: reading it from `Tolerance` alone, which cannot carry "a larger angle"; accepting values above pi, which would silently find nothing.
- Detection is on `dyn Curve`, cutting on `NurbsCurve`. Rejected: detection on `NurbsCurve` only, which edges stored as other curves could not use.
- A new `CreaseError`. Rejected: new `NurbsError` variants, since a crease angle is not a construction error.
- The join of a closed curve is not examined. Rejected: treating the start as a break, which it is not by the curve's `breaks()`; `with_start` decides it.
- Cutting returns `Vec<NurbsCurve>`. Rejected: one curve with full-multiplicity knots, since edges and faces need separate curves.
- Limit: rounding in stored control points can look like a crease at `1e-11` (a 0.1 mm circle 100 m from the origin has join angles near 1e-10). Rejected: an allowance for rounding in the rule; the caller passes a larger angle.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/154; `find_creases` at crates/nurbs/src/crease.rs:121 (`>=` at :130), with its doc at :99-118 on `Tolerance::is_parallel`, listed breaks only, the closed-curve join and the rounding limit; `angle_of_units` (`atan2`) at :61-62; `check_angle` at :91-97 (angle in (0, pi]); `CreaseError` at :20; `&dyn Curve` at :122 and `split_at_creases` in `impl NurbsCurve` at :137-147. The rejected `acos`, sampling inside spans, reading the angle from `Tolerance`, new `NurbsError` variants, one curve with full-multiplicity knots and a rounding allowance are the author's own, no source.
