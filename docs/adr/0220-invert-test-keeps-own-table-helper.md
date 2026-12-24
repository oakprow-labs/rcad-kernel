## PR #220 — 2026-12-13

`tests/invert_free.rs` keeps its own copy of B2's `Table` helper. Rejected: moving it into `tests/support/mod.rs` now, which would edit B2's test file while B3 plans that module.
Revisit: when B3's `tests/support` lands, switch to it; test-only and cheap.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/220; the copy `Table` at crates/topology/tests/invert_free.rs:57 and :72, and B2's original at crates/topology/tests/free_halfedges.rs:45 and :60. The rejected move into tests/support/mod.rs is the author's own, no source.
