## PR #141 — 2026-12-13

A free halfedge among those an Euler operator moves.
- It is refused before anything changes, by the function that collects the halfedges. Rejected: undoing the change after the error, which needs the inverse of each half-done step; and leaving it to B3, since the operators promise today that a failure changes nothing.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/141; crates/topology/src/euler.rs:479 `run`, which fails with `FreeHalfEdge` before anything moves; its callers at euler.rs:253, :335, :385 and :429. Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/141; crates/topology/src/euler.rs:479 `run`, which fails with `FreeHalfEdge` before anything moves; its callers at crates/topology/src/euler.rs:253, :335, :385 and :429; crates/topology/src/euler.rs:4-5 (an operator either succeeds or leaves the body as it was). The rejected undoing the change after the error is the author's own, no source.
