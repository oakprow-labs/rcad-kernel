## PR #329 — 2026-12-19

Doc and test comments in five files no longer mention the removed file format (follow-up to #328). Rejected: also renaming the `"STEP"` area names in the progress-map test's synthetic fixtures, because that would change an existing test for no reader's benefit. Revisit: if a later pass wants every string literal scrubbed; edit `crates/topology/tests/progress_map.rs` with the usual flag for a changed test.
