## PR #291 — 2026-12-15

Task S3, part a, `Body::validate_geometry` on edges.
- Distances are sampled, as the plan states: each edge is cut into smooth pieces at the union of the curve's and the p-curve's breaks, and each piece into 16 equal parameter steps (17 points), the ends exact. Rejected: closed-form cases only, which leaves out splines; a proven bound, which needs a distance bound for every pair of shapes and is the target with phase 5's surface bounds.
  Revisit: when phase 5's bounds exist; replace the sampler in `crates/topology/src/geometric.rs`, same API.
- 16 steps. Rejected: 8 (`CREASE_SAMPLES_PER_SPAN`), too coarse for a check whose job is finding faults; 64, a cost per edge with no measured need. A power of two, so the sample parameters are exact.
  Revisit: if a real file has a fault between samples; change `Body::GEOMETRY_SAMPLES_PER_PIECE`. Cheap.
- The checks run in phases after `validate()`: p-curve range, p-curve in the surface's domain, vertices at curve ends, surface at the p-curve against the curve. Each returns the first fault, at the first failing sample. Rejected: the worst sample, which needs every sample and is still only a sample; every fault, since `validate` reports the first.
- Vertex and curve-end comparisons, and `S(p(t))` against `C(t)`, use `numeric::coincident` exactly, strictly `<`: for a vertex at the larger of the vertex's and the edge's effective tolerances, for a p-curve at the edge's alone (a face has none). Reported distances are `f64` and informational.
- The range must be exactly equal and the domain test is inclusive and exact. Rejected: a tolerance in parameter space, which design.md does not give.
- The error is an enum over `ValidationError` and a `Misfit` with the same fields for every kind (kind, entity, distance, parameter), and the enum and the kind are `#[non_exhaustive]`. Rejected: struct variants with per-kind fields, which make every caller match each kind; new variants on `Fault`, which is `Copy + Eq` and carries no numbers.
  Revisit: before anyone outside the workspace uses it; changing it is a breaking change to `GeometricError` in `crates/topology/src/geometric.rs`.
- `VertexOffCurve` names the edge, so `parameter` refers to it: the curve's start for the first vertex, the end for the other. Rejected: naming the vertex, which has several edges.
- Pieces are not cut at surface breaks. Listed in docs/enhancements.md.
- A shape that cannot be evaluated where a check needs it is `MisfitKind::NotEvaluable` with an infinite distance, not a separate error. Rejected: passing it as `Structure`, which is for `validate()`'s faults.
- Prior art: none consulted.
- Interaction with T3 (#290): no allowance for rounding in this check yet. Rejected for now: adding one here before both are on dev, since its size depends on what T3 stores. Revisit: once #290 and this PR have merged; add the term in `crates/topology/src/geometric.rs` (recommended) or in `crates/step/src/import/gaps.rs`. Cheap to reverse.

Sources: the plan's S3 task and its decision ([docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/plan.md)); the tolerance model in [docs/design.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/design.md); T2's exact predicate, merged as [#270](https://github.com/oakprow-labs/rcad-kernel/pull/270); T3's stored values in [#290](https://github.com/oakprow-labs/rcad-kernel/pull/290); `CREASE_SAMPLES_PER_SPAN` in `crates/nurbs/src/crease.rs`. Rejected alternatives with no source are the author's own.

Edit (2026-12-15): the rounding allowance was taken up after #290 and #291 merged, on branch `aws/s3-rounding-allowance`, in `crates/topology/src/geometric.rs` as recommended here. Its entry is docs/decisions/PR-293.md. The comparison of the surface at a p-curve is no longer at the edge's tolerance alone: it adds `64 * f64::EPSILON` times the curve point's largest coordinate (at least 1), still strictly `<`.
