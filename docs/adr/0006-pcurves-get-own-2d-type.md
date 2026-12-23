## PR #6 — 2026-12-11

P-curves get their own 2D curve type, as task 6a after the halfedge types.
Rejected: building it before task 6, which would hold up topology; task 6 only
has to decide where p-curves are stored. Rejected: reusing the 3D `Curve` with
`z = 0`, which lets a parameter-space curve pass for a model-space one.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/6; docs/plan.md:58-71 (task 6, which decides where p-curves live, and task 6a, the 2D curve task); docs/design.md:253-262 (p-curves stored on the halfedge, sharing the edge curve's parameter, a phase 1 structural decision); docs/design.md:496-498 (2D and 3D types kept separate so neither can pass for the other); crates/geometry/src/curve2.rs:15 (`Curve2` trait); crates/geometry/src/curve.rs:11 (`Curve` trait, 3D). Rejected: building 6a before task 6 (the author's own, no source); reusing the 3D `Curve` with z = 0 (the author's own, no source beyond design.md:496-498).
