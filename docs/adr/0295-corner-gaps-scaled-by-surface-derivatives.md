## PR #295 — 2026-12-15

Task S3, part b: the loop check in `Body::validate_geometry`.
- Each corner's gap is taken in (u, v) and scaled by the surface's first derivatives at the end of the first p-curve: `|S_u du + S_v dv|`, compared with `numeric::coincident`, strictly `<`. Rejected: the distance in space between the two ends, which passes a loop a whole turn apart on a cylinder (the half-cylinder of the import entries). Also rejected: a tolerance in parameter space, which design.md does not give. Also rejected (the author's own): the exact chord `2 r sin(δ/2)`, which needs a closed form for each surface; the plan's oracle formula stays the measure for S3a's edge checks.
  Revisit: when phase 5's surface bounds exist, measure the gap along the surface; change `check_corner` in `crates/topology/src/geometric.rs`, same API. Cheap.
- The tolerance at a corner is the largest of the effective tolerances of the vertex and the two edges. Rejected: their sum, which would let tolerances add up around a loop. Also rejected: the vertex's alone, which ignores a loose edge.
- A fault is the new `MisfitKind::PcurvesApart`, at the halfedge that ends at the corner, with `parameter` where it ends on its curve. Rejected: naming the loop, which gives no corner; naming the vertex, which several loops share. Additive on a `#[non_exhaustive]` enum.
- Loops are walked from the halfedge their boundary names, last corner back to the first, and the first fault is returned, after all edge checks. This is the order of S3a.
- The collapsed-side marker of P4-19 has a private place, `corner_gap_allowed`, which allows no gap today. Rejected: a public hook before P4-19 defines the marker.
  Revisit: P4-19; replace the body of `corner_gap_allowed`. Cheap.
- Sampling: the loop check evaluates corners only. S3a's sampling decision is unchanged.
- An earlier draft of this check (branch `aws/geometric-validity`, our own code) also scaled to first order. It was read for ideas, and none of its code was taken.
- Prior art: none consulted.

Sources: the S3 task in [docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/plan.md); geometric validity and the tolerance model in [docs/design.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/design.md); S3a's entry, [docs/decisions/PR-291.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0291-validate-edge-geometry-by-sampling.md); the half-cylinder import entries in [docs/enhancements.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/enhancements.md). Rejected alternatives with no source are the author's own.

Edit (2026-12-22): P4-19 removed `corner_gap_allowed` instead of replacing its body. No corner is allowed a gap: at a collapsed side the check became stricter, because the gap scaled at the end is zero there whatever it is (`check_corner` in `crates/topology/src/geometric.rs`).
