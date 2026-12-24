## PR #34 — 2026-12-12

A body is saved with each entity's links as stable IDs, and loaded in two
passes: entities first, with unlinked handles, then links, then `validate()`.
Rejected: saving arena handles, which are not stable across a rebuild, and
loading by replaying Euler operators, which would need an operator history
that the body does not keep.

The record saves the source's last ID, and loading advances the given source
past it. Rejected: advancing only past the largest saved ID, which would give
out again an ID removed before saving.

Task 11 is split into 11a and 11b in plan.md, at the owner's request, to keep
each review small.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/34; crates/topology/src/record.rs:254 (`Body::record`), :257 (`last_id` from the source), :353 (`Body::from_record`), :29 (`BodyRecord::last_id`); crates/topology/src/stable_id.rs:62 (`IdSource::last`), :67 (`IdSource::skip_past`); docs/design.md:186-197 (stable IDs are for persistence, arena handles only for traversal); docs/plan.md:105-113 (task 11 split into 11a and 11b). The rejected options (replaying Euler operators, advancing past the largest saved ID only) are the author's own, with no source.
