## PR #37 — 2026-12-12

Phase 1's `orient2d`/`orient3d` return the plain sign of the `f64`
determinant, with the signature phase 2 keeps. Rejected: a tolerance band
around zero, as design.md's "tolerance-based" suggests, because an exact sign
has no tolerance, so phase 2 would change every call site, and a band on a
determinant is in area or volume units, not mm.

They take coordinate arrays, since `numeric` sits below `geometry` and has no
point type; overflow and non-finite input give `None`. Rejected: a new error
type, for a case with nothing to report but "no answer".

Task 14 is split into 14a and 14b in plan.md, with the owner's approval,
because phase 1 had no orientation predicate for the corpus to exercise.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/37; crates/numeric/src/orientation.rs:29 (`Sign`), :66 (`orient2d`), :103 (`orient3d`); docs/design.md:38-40 (phase 1 uses tolerance-based `f64` comparisons, which this PR departs from); docs/design.md:41-44 (phase 2 exact arithmetic, Shewchuk); docs/design.md:1072 (Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates*); docs/plan.md:128-133 (task 14 split into 14a and 14b). The rejected options are the author's own, with no source.
