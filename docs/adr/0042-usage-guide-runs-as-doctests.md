## PR #42 — 2026-12-12

The usage guide lives in docs/usage.md and runs as doctests of `topology`,
through `include_str!` on a `#[cfg(doctest)]` item. Rejected: a guide with
untested snippets, which drifts from the API. Rejected: the same code in
crate-level rustdoc, which the docs folder and README cannot link to as a page.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/42; crates/topology/src/lib.rs:38-41 (the cfg(doctest) item that includes docs/usage.md); docs/usage.md (the guide, run as doctests); crates/kernel/tests/usage.rs:1-6 (keeps the kernel copy of its text block in step). Rejected options not cited above are the author's own, no source.
