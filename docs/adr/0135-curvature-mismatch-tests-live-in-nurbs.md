## PR #135 — 2026-12-13

Task 29, third PR: tests on NURBS surfaces. Task 29 is complete.
- They are in `nurbs`, which can see both crates. Rejected: in `geometry`, which would need a dev-dependency on a crate above it.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/135; crates/nurbs/Cargo.toml:10 (`nurbs` depends on `geometry`); crates/geometry/Cargo.toml:19-20 (`geometry` has only a dev-dependency on `shape-checks`, none on `nurbs`); crates/nurbs/tests/curvature_boundary.rs:5 (the tests use `geometry`). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/135; crates/nurbs/Cargo.toml:10 (`nurbs` depends on `geometry`); crates/geometry/Cargo.toml:19-20 (`geometry` has only a dev-dependency on `shape-checks`, none on `nurbs`); crates/nurbs/tests/curvature_boundary.rs:5 (the tests use `geometry`).
