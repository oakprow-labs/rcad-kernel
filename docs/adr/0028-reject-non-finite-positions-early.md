## PR #28 — 2026-12-12

Operators refuse a non-finite position before inserting anything, using
geometry's `Point3::is_finite`, now public. Rejected: rolling back after the
insert, and a copy of the rule in topology that could drift.

Each refusal gets its own variant (`NotOuterLoop`, `ShellHasOtherFaces`,
`ClosedEdge`), and `ShellHasOtherLoops` is renamed rather than kept. Rejected:
reusing `NotAnotherHole` or `EdgeInsideLoop`, which mean other things.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/28; `Point3::is_finite` at crates/geometry/src/vector.rs:31; the refusal before insertion in `make_vertex_face_shell` (crates/topology/src/euler.rs:66) and `make_edge_vertex` (euler.rs:155); `Fault::NonFinitePosition` at crates/topology/src/validate.rs:521; variants `ShellHasOtherFaces`, `NotOuterLoop`, `ClosedEdge`, `NonFinitePosition` at crates/topology/src/error.rs:23, 27, 30, 69, returned at euler.rs:123, 129, 192; the unchanged `NotAnotherHole` and `EdgeInsideLoop` at error.rs:35 and 38; `ShellHasOtherLoops` no longer exists. The rejected options are the author's own, with no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/28; `Point3::is_finite` at crates/geometry/src/vector.rs:31; the refusal before insertion in `make_vertex_face_shell` (crates/topology/src/euler.rs:61, check at :66) and `make_edge_vertex` (:149, check at :155); `Fault::NonFinitePosition` at crates/topology/src/validate.rs:521; variants `ShellHasOtherFaces`, `NotOuterLoop`, `ClosedEdge`, `NonFinitePosition` at crates/topology/src/error.rs:23, 27, 30, 69, returned at crates/topology/src/euler.rs:123, 129, 192; the unchanged `NotAnotherHole` and `EdgeInsideLoop` at crates/topology/src/error.rs:35 and 38; `ShellHasOtherLoops` no longer exists. The rejected options are the author's own, with no source.
