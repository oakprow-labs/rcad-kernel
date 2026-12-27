## PR #40 — 2026-12-12

Orientation predicates rescale their differences by a power of two before the
determinant, so the squares cannot overflow or flush to zero. Rejected:
returning `None` at extreme scales, which is what the code did before.
Rejected: computing the determinant in extended precision, which is the job
of phase 2's exact predicates. A power of two is exact, so every answer phase 1
gave before is unchanged.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/40; crates/numeric/src/orientation.rs:89-91 and :129-131 (exact paths that rescale by the common exponent from crates/numeric/src/exact.rs:44); crates/numeric/tests/orientation.rs:95 and :241 (answers at every scale); :111 and :253 (answers when a difference overflows, renamed from the has_no_answer tests, see docs/test-changes.md); crates/numeric/src/orientation.rs:64-68 (None now only for non-finite input); docs/design.md:342-346 (own three-stage predicates after Shewchuk's error bounds); docs/design.md:1072-1073 (Shewchuk, Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates)
