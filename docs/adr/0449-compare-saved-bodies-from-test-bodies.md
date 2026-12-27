# 449. Compare saved bodies by PR #89's rule, from test-bodies

Status: accepted, 2026-12-27.

## Context
P4-32 asks that every operation's result is saved, loaded and compared by PR #89's rule, with spline data bit for bit, fitted p-curves as paths within the import tolerance, and the same markers. Phase 5 uses the comparison too. PR #352 kept it in `kernel`'s tests and said to move it to `test-bodies` if another crate needed it.

## Decision
- The comparison is `test_bodies::same`. The save and load step, which needs `serde_json`, stays in `crates/kernel/tests/round_trip.rs`.
- Vertex positions, splines of edges and faces, and markers are compared bit for bit.
- Other curves, surfaces and p-curves agree within 1e-12 times the body's largest length, at least 1 mm (`<=`): vertex coordinates, origins of analytic shapes, radii and domains in mm, all from the saved body. At 1e6 mm the limit is 1e-6 mm, under the default linear tolerance.
- Every `NurbsCurve2` p-curve counts as fitted, since a record does not say how it was made. Its limit is `Tolerance::max_entity_linear` (`<`), which at the default is the 1e-4 mm import tolerance of PR #89.
- Domains of curves, surfaces and p-curves are compared. PR #89 left surface domains out only because a STEP file has none. A p-curve outside its surface's domain counts by the surface's first derivatives.
- Links are compared exactly, outgoing halfedges and loops' first halfedges included, since our records store them.
- The loaded body's last ID is not lower than the saved one's.

## Rejected
- Comparing the two `BodyRecord`s for equality (PR #352).
- A limit relative to each point's own distance from the origin (the author's own): it refused correctly loaded tilted bodies of 1e4 mm and more, since a point near the origin is computed from large numbers.
- A fixed 1e-4 mm limit that ignores the caller's tolerance (the author's own).
- Holding exact spline p-curves to 1e-12 by guessing which were fitted (the author's own).
- Equal last IDs (the author's own): bodies that share a source of IDs may differ there without fault.
- Moving the JSON step to `test-bodies`, which would need `serde_json` as a normal dependency there (PR #352).
- A golden file of a saved body (the author's own): P4-32 does not ask for one.

## Consequences
- `test-bodies` depends on `records`.
- Every earlier round-trip test is held to the new rule. A spline p-curve's limit is ten times what it was.
Revisit: if a record ever says that a p-curve was fitted, give the others the rounding limit; a change in `compare_paths` only.
Revisit: if a crate other than `kernel` needs the JSON step, move it to `test-bodies`; test code only.

## Sources
docs/plan.md (P4-32); docs/adr/0089-step-import-at-looser-tolerance.md; docs/adr/0352-compare-saved-bodies-through-public-api.md; crates/numeric/src/tolerance.rs (`max_entity_linear`). No other kernel's code was read.
