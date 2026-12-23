## PR #268 — 2026-12-15

STEP reads `B_SPLINE_CURVE_WITH_KNOTS` and its rational combined instance as edge curves on planes. Sources: [plan S5 and task 24](../plan.md), [design.md's crate order](../design.md) (nurbs before step), the S4 entity layout in [writer.rs](../../crates/step/src/writer.rs) (PR #259), the tests in [import_spline_curves.rs](../../crates/step/tests/import_spline_curves.rs).

- **`NurbsCurve::pcurve_on_plane` is public**, as S5 says, because phase 4's caps need the same map. Rejected (the author's own): keeping it `pub(crate)` and copying the map into `step`.
- **The p-curve is exact:** `pcurve_on_plane` on the restricted curve, so it shares the edge's parameter and orientation. Rejected: fitting it through S7, which is not exact when the plane map already is.
- **Restricting to the vertices (task 26):** from the first parameter within tolerance of the start vertex to the last within tolerance of the end vertex, keeping the curve's own parameters. It is found by sampling plus bisection of the slope. A knot or domain end within tolerance snaps in place. A vertex off the curve takes the nearest parameter, and the existing gap check refuses it. Rejected (the author's own): reparametrizing the edge, and Bézier root finding.
- **Unclamped input is clamped on reading** through `NurbsCurve::from_unclamped`, per task 24's rule. The shape and the parameter are kept. Rejected: refusing it.
- **Closed edge on one vertex:**
  - A vertex at a domain end takes the whole curve.
  - An unclamped or periodic curve with the vertex inside is restarted there over one period, with `with_start` and the knots shifted to `[t_v, t_v + period]`.
  - A clamped curve with the vertex inside is `Unsupported`, naming the entity. This narrows S5's "split at its seam vertex" (our own scoping for this PR); the rest is an entry in docs/enhancements.md.
  - Rejected: splitting into two edges, which changes the vertex count.
  - A `with_start` failure (a crease, or open ends) is `Unsupported` too, rather than a new error variant (the author's own choice).
- **Errors:** degree 26 or more, forms without their own knots, and a combined instance with another part are `Unsupported`, by keyword. A broken spline is `Malformed { keyword, instance, detail }`, with the nurbs error's text as its detail. Knot multiplicities out of range, and knot and multiplicity counts that differ, get their own detail text and are checked before allocating. Rejected: a new error variant.
- **A spline on a face that is not a plane** stays `Unsupported` (S6/S7 fit it).
- **`step` depends on `nurbs`.** This is internal, with no new external dependency.

Revisit: if a file has a vertex the sampling misses (a double pass within one sample step), switch `find` to Bézier root isolation; the change is local to `crates/step/src/import/spline.rs` and cheap to reverse. Restarting a clamped closed curve is additive.
