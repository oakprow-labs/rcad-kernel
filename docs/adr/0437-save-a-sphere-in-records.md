# 437. Save a sphere in records

Status: accepted, 2026-12-25 (provisional until GP approves the record format).

## Context
G6 part 1 (PR #246, ADR 0246) built `Sphere` and left `SurfaceRecord::Sphere` for the rest of G6, and ADR 0362 says a `Sphere` has no record 'until the rest of G6'. The track rule in docs/plan.md ('Each adds its variant to the `records` crate, with a JSON round trip') makes the record part of G6. Cone got its record before G5 was ticked, and Torus got its as G7 part 4.

## Decision
`SurfaceRecord::Sphere { frame, radius, u_domain, v_domain }` stores what `Sphere::new` takes, except the tolerance, which comes from `build(tolerance)` as for every other shape. `build` runs frame, then u range, then v range, then `Sphere::new`, so errors are the constructor's own and arrive in the same order as for Cone and Torus. A body on a sphere is therefore saved, and a test that said it was not is replaced.

## Rejected
- Leaving the record to a later 'format task'. There is no such task in docs/plan.md; ADR 0246 and ADR 0362 both name the rest of G6 (the author's own reading of those two files; no external source).
- Storing the tolerance the sphere was built with, so a loaded sphere is the saved one regardless of the caller's tolerance. Cone, Torus and Plane records do not; a record is judged at the tolerance it is built with (the author's own).
- A `Sphere` as a spline in the record, so no new variant is needed. It would lose the exact normal rule (the author's own).

## Consequences
- The JSON of the record is `{"kind":"Sphere","frame":...,"radius":...,"u_domain":...,"v_domain":...}`.
- `SurfaceRecord` is not `#[non_exhaustive]`, so the new variant breaks an exhaustive `match` outside the repo, as Cone and Torus did.
- Like every frame-based record, a reloaded sphere on a tilted frame need not be `==` to the original: `Frame` normalizes its axes again, and an axis can move by a few ulps (5.7e-16 at most in the reviewer's random sweep; the length of the axis difference, measured on spheres built then reloaded). Radius, domains and origin come back exactly. Compare within tolerance. The test `a_sphere_rebuilds_equal_from_its_record` holds for the frame it uses, not for every frame.
- G6 is ticked with this PR. README.md and docs/PROGRESS.md do not say so yet: a docs pass after the release corrects README.md, and docs/PROGRESS.md changes at a release.
Revisit: if the enum becomes `#[non_exhaustive]` or the format is versioned, change `SurfaceRecord` in crates/records/src/lib.rs; the cost is one variant and its tests.

## Sources
https://github.com/oakprow-labs/rcad-kernel/pull/246; docs/adr/0246 and 0362; docs/plan.md G6 and 'Rules for every shape in this track'; crates/records/src/lib.rs `SurfaceRecord`; the author's own for the rejected options.
