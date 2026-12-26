# 427. Optimise test-bodies for the mutation checks

Status: accepted, 2026-12-26.

## Context

[ADR 0422](0422-optimise-lower-crates-for-mutation-checks.md) builds the lower
crates at opt-level 1 for the nightly mutation checks and leaves the others at
0. It did not measure `test-bodies`, the test support crate that measures the
bodies the `kernel` tests build. In a try-out run two shards were near the end
of the `kernel` mutants after 208 of 300 minutes, with `test-bodies` and
`topology` to come
([run 51901881099](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51901881099)).

## Decision

Build `test-bodies` at opt-level 1 too. One run each on one machine: the
`kernel` tests take 87.9 CPU seconds in place of 102.1, those of `test-bodies`
28.1 in place of 51.3, and those of `topology` the same.

## Rejected

Both are the author's own.

- `construct`, `intersect` and `fit` at 1 as well: 87.6 CPU seconds for the
  `kernel` tests, no real gain, and their own mutants would rebuild more
  slowly.
- Leaving it: the estimate for a shard is 260 to 270 of 300 minutes.

## Consequences

- A mutant in `test-bodies` takes 4.6 CPU seconds to rebuild in place of 1.1.
- Revisit: as in ADR 0422.
