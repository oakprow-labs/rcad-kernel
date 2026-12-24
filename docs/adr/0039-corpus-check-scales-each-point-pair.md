## PR #39 — 2026-12-12

The corpus's exact coincidence check scales each pair of points by its own
power of two and squares only gaps shorter than the tolerance. Rejected: one
fixed scale for every input, which covered only 1e-6 to 1e-4 mm, and a
big-number dependency, for a check that fits in `i128`.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/39; `exactly_within` at crates/topology/tests/degenerate.rs:55 (scale from the pair's own values, `lowest` at :57, `scaled` at :62 failing rather than rounding); the overflow assert `tol < 1 << 62` at :75; squaring only gaps below the tolerance at :78-84; boundary test `the_exact_test_is_strict_at_the_tolerance` at :92; docs/design.md:145 ("Dynamic range"). The fixed 2^75 scale no longer exists in that file. The big-number rejection is the author's own, with no source.
