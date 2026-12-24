## PR #76 — 2026-12-12
- The freeze stress test runs as parallel shards, one agent per area or input range, each using every core in release. Rejected: one agent per predicate, which made the coincidence run the slowest part of the phase 2 freeze.
Revisit: if shards start overlapping or missing ranges, give each a written list of the ranges it owns.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/76; CLAUDE.md:41 (parallel stress shards, one agent per area or input range); the PR body (one agent doing a million coincidence cases in turn was the slowest freeze step). The rejected option, one agent per predicate, is the author's own.
