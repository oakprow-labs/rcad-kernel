## PR #297 — 2026-12-15

Recorded as an enhancement, not fixed: S3b's corner test stays at the bare tolerance with no rounding allowance, since no real file is known to trip it and #293's tests keep their corners closed. Rejected for now: giving the corner test the p-curve check's allowance straight away (the author's own option), since it would loosen a check that has no failing case to justify it.
Revisit: if an imported file fails the corner test by rounding alone; scale the corner tolerance in `crates/topology/src/geometric.rs` the way the p-curve check does. Cheap.

Sources: [#295](https://github.com/oakprow-labs/rcad-kernel/pull/295) (corner check), [#293](https://github.com/oakprow-labs/rcad-kernel/pull/293) and its `Edit (2026-12-15)` paragraph in docs/decisions/PR-293.md.
