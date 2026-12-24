## PR #219 — 2026-12-13

Task B3, part 3, `Body::remove_faces`.
- `remove_faces` returns `()`. Rejected: returning the new shells or cycles, which no task needs yet.
  Revisit: when phase 5 needs the new cycles; a return value is a breaking signature change to `remove_faces` and every caller.
- A shell that falls apart keeps its handle and ID for the part with its first remaining face; each other part gets a new shell, in the order of its first face. Rejected: making every part new, which renames a shell that kept faces; refusing, which the plan rules out.
- Every surviving free halfedge is relinked to the free halfedge that starts where it ends: B2's rule of one free halfedge per vertex taken as the definition, after a `PinchedBoundary` check that makes it well defined. Rejected: splicing cycles edge by edge, which needs a case for each way two boundaries meet.
- The whole result is planned first, the new shells (the only step that can fail) are made next, and only then is anything removed, in storage order. Rejected: removing as it goes and undoing a half-done removal on failure.
- A vertex goes only if a removed halfedge started at it or a removed face's lone-vertex loop named it, and nothing left starts there. Rejected: removing every vertex that nothing left uses, which would also remove a vertex the call never touched.
- `remove_faces(&[f])` and `remove_face(f)` agree wherever the latter succeeds (same handles, same record); a test checks every accepted face of six bodies. They stay separate code (decided in part 1).

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/219; docs/plan.md:614-640 (task B3, `remove_faces`, each part its own shell); `remove_faces` crates/topology/src/boundary.rs:150; new shells made at boundary.rs:158-175; `plan_removal` boundary.rs:182; relink and pinch check at boundary.rs:224-231; `PinchedBoundary` crates/topology/src/error.rs:52; `apply_removal` boundary.rs:309; vertex rule test boundary.rs:454; single-face agreement test crates/topology/tests/remove_faces.rs:1200; free halfedge definition docs/design.md:244. The rejected options (returning shells, making every part new, splicing cycles edge by edge, removing as it goes, removing every unused vertex) are the author's own, no source.
