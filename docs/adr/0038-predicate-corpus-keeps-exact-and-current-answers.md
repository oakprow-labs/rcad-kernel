## PR #38 — 2026-12-12

Each corpus case keeps its exact answer next to the phase 1 answer, and the
tests assert the phase 1 one. Rejected: asserting only the exact answer with
the failing cases `#[ignore]`d, which hides them from CI; and asserting only
today's answer, which loses what phase 2 must reach.

Exact answers come from how the points are built (a line and plane through
exactly representable points) and, for distances, from integer arithmetic in
the test. Rejected: a big-number dependency, for checks that fit in `i128`.

The near-coincident cases are recorded as a distance-against-tolerance
question, which exact orientation predicates do not settle; whether phase 2
makes that comparison exact is left open.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/38; crates/numeric/tests/degenerate.rs:1-8 (exact answers worked out by hand from how the points were built); crates/topology/tests/degenerate.rs:1-8 (exact answers in integer arithmetic) and :27 `parts` (`i128`); crates/numeric/src/orientation.rs:66 `orient2d` and :103 `orient3d` (the predicates the corpus tests); docs/design.md:41-44 (phase 2 makes orientation and coincidence exact). The rejected options are the author's own, with no source.
