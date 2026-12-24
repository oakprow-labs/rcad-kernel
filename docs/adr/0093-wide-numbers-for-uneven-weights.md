## PR #93 — 2026-12-12

NURBS weights further apart than an `f64` ratio can hold, from a stress test of c8c4d0b.
- Below the 2^-500 threshold, de Boor's step carries weights as a mantissa and an integer exponent. Rejected: dividing by the largest (PR #90), which loses weights that decide the point; scaling by a power of two, which still can't hold a subnormal and a near-`MAX` weight at once; and refusing uneven weights at construction, since the curve is well defined.
  Revisit: if such weights matter for speed; the change stays inside `deboor.rs`.
- Derivatives return `Overflow` when the weight sum is under 2^-969 of the largest local weight (`<`), where subnormal rounding could reach the answer. Rejected: leaving it to a non-finite result, which let wrong numbers through; and the wide exponent for derivatives too, for weights no operation makes.
  Revisit: if a real curve hits the limit (see enhancements.md); the change would be in `Core::derivatives`.

Edit (2026-12-12): the 2^-969 limit does not make every derivative sure. High orders over a long parameter span can still be wrong without an error for weights over about 250 decades apart (PR #96, enhancements.md).

Edit (2026-12-12): derivatives now use the wide exponent too, and the 2^-969 limit is gone (PR #99).

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/93; crates/nurbs/src/deboor.rs:5 (2^-500 threshold); crates/nurbs/src/deboor.rs:26 (Wide numbers, whose exponent cannot run out); crates/nurbs/src/wide.rs:51 (Wide); crates/nurbs/src/shared.rs:228 (derivatives in Wide, as PR #99 made them) and :232 (EvalError::Overflow); crates/nurbs/tests/uneven_weights.rs:79 (random_weights_over_the_whole_range_match_the_oracle); https://github.com/oakprow-labs/rcad-kernel/pull/90 (the rejected division by the largest weight); https://github.com/oakprow-labs/rcad-kernel/pull/96 and https://github.com/oakprow-labs/rcad-kernel/pull/99 (the later edits). The 2^-969 limit no longer exists in crates/nurbs/src. The other rejected options are the author's own, no source.
