## PR #45 — 2026-12-12

Example bodies are built by code under `examples/shared/` that the examples
and tests both include by `#[path]`, and the golden tests compare JSON byte for
byte. Rejected: copying the builders into the tests, which drift, and comparing
within tolerance, which the axis-aligned fixtures do not need. Broken inputs are
made by editing a fixture inside the test. Rejected: checked-in invalid
fixtures, which `make_bodies` could overwrite.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/45; crates/topology/examples/shared/bodies.rs:59 (square_sheet and the other shared builders); crates/topology/examples/make_bodies.rs:13 and crates/topology/tests/examples.rs:10-12 (both include the shared files by #[path]); crates/topology/tests/examples.rs:117 and :128 (byte-for-byte golden comparisons). Rejected options not cited above are the author's own, no source.
