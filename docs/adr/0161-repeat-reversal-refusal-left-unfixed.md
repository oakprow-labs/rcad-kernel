## PR #161 — 2026-12-13

A reversed curve that refuses to reverse again (stress, ~3 in 10,000) is documented and pinned by a test, not fixed. Rejected for now: mirroring from the nearer end, which changes the formula recorded for P4-2 and can move other knots by an ulp, too late before a freeze.
Revisit: when a loft or sweep needs to reverse a section back; change `image` in crates/nurbs/src/reverse.rs and the test that pins the refusal. Cheap to reverse: one function and one test.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/161; crates/nurbs/src/reverse.rs:19 (image closure), :37 (mirrored knots), :62 (reversed, doc comment on the refusal at :59-60); test a_reversed_curve_can_refuse_to_reverse_again at crates/nurbs/tests/reverse.rs:417; docs/enhancements.md:1869 (Reversing a reversed curve can fail) and :1882 (option 1, mirror from the nearer end, the rejected-for-now option).
