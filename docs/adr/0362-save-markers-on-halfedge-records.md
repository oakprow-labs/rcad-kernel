## PR #362 — 2026-12-22

Task P4-19, part 3: saving and loading the marker of a collapsed side. The record field and its type are provisional until GP approves them.

- **The marker is an optional field on the halfedge's record,** left out of JSON when there is none, as `same_sense` is (docs/plan.md, P4-19; crates/topology/src/record.rs:105). A body without markers writes the same bytes, and older JSON loads. Rejected, the author's own: a separate list of markers on `BodyRecord`, like `parents`, which needs its own checks for duplicate and unknown IDs.
  Revisit: if records get a version number; an older build ignores the field and drops the marker without saying so. Renaming the field after release breaks saved files and callers.
- **`CollapsedSideRecord` holds the p-curve and `reversed`, and JSON must have both** (crates/topology/src/record.rs:111). Rejected, the author's own: leaving `reversed` out when `false`, which would read a lost flag as a path run the wrong way.
  Revisit: making it optional later breaks no file.
- **`CollapsedSideRecord` is not `#[non_exhaustive]`,** like the other record types, so callers can build one. Rejected, the author's own: marking it, which would need a constructor that no other record has.
  Revisit: before the first release; adding a field after that breaks callers that build one.
- **A marker on a free halfedge is `LoadError::PcurveWithoutLoop`,** whose doc now covers both p-curves. Rejected, the author's own: a new variant, one more public name for the same mistake.
  Revisit: cheap; `LoadError` is `#[non_exhaustive]`.
- **A marker that does not fit loads,** as wrong winding does (docs/enhancements.md, "Checking loaded records in full"), and `validate_geometry` refuses it. Rejected, the author's own: running the geometric check on loading, which would also refuse bodies that load today.
  Revisit: with a strict load; the change is at the end of `Body::from_record` in crates/topology/src/record.rs.
- **The sphere's round trip is tested on a 9x5 rational spline.** An analytic `Sphere` has no `SurfaceRecord` until the rest of G6 (docs/decisions/PR-246.md), so a body on one is still `NoGeometryRecord`. Rejected, the author's own: adding the sphere's record here, which is another task's format change.
- This removes the refusal that docs/decisions/PR-351.md left for P4-19.
- Prior art: none consulted.

Sources: docs/plan.md:1399-1419 (P4-19); docs/design.md:418 ("Degenerate boundaries"); docs/decisions/PR-351.md; docs/decisions/PR-246.md; tests in crates/topology/tests/collapsed_side_records.rs.

Edit (2026-12-25): PR #PRNUM. The sphere now has a record, `SurfaceRecord::Sphere`, so a body on an analytic sphere is saved. Only the sixth bullet's statement that a `Sphere` has no record is overtaken; the spline round trip is still tested, and the test that asserted the refusal was replaced.
