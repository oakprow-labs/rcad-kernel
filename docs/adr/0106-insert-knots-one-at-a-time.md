## PR #106 — 2026-12-12

Task 26, first half.
- Knots are inserted one at a time by Boehm's rule (The NURBS Book, ch. 5), with points and weights blended as a pair, as de Boor's step does. Rejected: blending weighted points `w P` and dividing afterwards, which overflows for large coordinates and loses digits for uneven weights; and inserting all copies at once, which saves little at these degrees.
- Each new coordinate and weight is clamped between the two it came from, so a shared coordinate stays exact. Rejected: leaving the rounding, which lets a flat curve leave its plane by an ulp.
- If a new weight would be subnormal, all weights are scaled by 2^52, and if that overflows it is an error. Rejected: rounding the weight, which changes the shape; and always scaling, which changes weights that need no change.
  Revisit: if fitting or STEP import needs a weight-ratio limit.
- A knot at an end of the domain is an error even when inserted 0 times. Rejected: accepting it as no change, which makes the answer depend on the count.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/106; Piegl & Tiller, The NURBS Book, ch. 5 (Boehm's rule), cited in crates/nurbs/src/insert.rs:1-2 and named in docs/design.md:1090 (Piegl & Tiller, The NURBS Book); de Boor's algorithm in crates/nurbs/src/curve.rs:104 and crates/nurbs/src/curve2.rs:111; `insert_knot` in crates/nurbs/src/insert.rs:16 and crates/nurbs/src/insert.rs:45; clamp `between` in crates/nurbs/src/insert.rs:224; 2^52 scaling and subnormal check in crates/nurbs/src/insert.rs:8 and crates/nurbs/src/insert.rs:205-206; end-of-domain check `check_inside` in crates/nurbs/src/insert.rs:30-35; `WeightsTooFarApart` in crates/nurbs/src/error.rs:61; `KnotNotInside` in crates/nurbs/src/error.rs:36. Rejected options have no source: the rejected options are the author's own.
