## PR #46 — 2026-12-12

Random Euler operator sequences are tested with a seeded generator written in
the tests, not `proptest`. Rejected: `proptest`, a dependency for one test
pattern, in a kernel meant to stay near-dependency-free. Fixed seeds make each
failure repeat; what is lost is shrinking a failure to its smallest case.
docs/design.md now says this, and that a loop may be a lone vertex (PR #8).

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/46; docs/design.md:1011-1014 (property-based testing done with a seeded generator, not proptest, giving up shrinking); crates/topology/tests/euler.rs:469-473 (random_sequences_keep_every_invariant, seeded generator); docs/design.md:237-239 (a loop may be a lone vertex, which MVFS creates); https://github.com/oakprow-labs/rcad-kernel/pull/8 (topology arenas, where lone-vertex loops came in)
