## PR #35 — 2026-12-12

The box builder lives in the test, not the library: the task asks for proof
that the operators compose, not for a box primitive. Rejected: a public
`make_box`, which would be API with no caller yet.

P-curves are worked out from the geometry (the face with the box on a
halfedge's left), not read back from the operators. Rejected: taking each
halfedge's face from the body, which would let a misplaced halfedge pass.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/35; crates/topology/tests/box.rs:244 (`build`, the box built in the test), :218 (`split`, the operator steps), :138 (`side_of`, the face from geometry), :150 (`pcurve`, p-curves from geometry); no `make_box` exists in the crates. The rejected options are the author's own, with no source.
