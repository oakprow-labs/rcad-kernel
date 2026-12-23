## PR #84 — 2026-12-12

Task 24, `nurbs`: knot vectors, curve points, basis values.
- Control points and weights are stored as a pair. Rejected: pre-multiplied points, whose positions cannot be read back exactly. De Boor runs in affine form (convex blends of points, weights tracked beside them), so an end parameter returns its control point bit for bit and no weighted sum overflows.
  Revisit: if profiling shows the affine step is slower than the homogeneous one; benchmark before changing, since exact ends would be lost.
- Weights are strictly positive and finite. Rejected: any sign, since a negative weight takes the curve outside its control points and breaks bounding boxes. Weights are not bounded above or below otherwise; if their sum underflows at evaluation, `point_at` returns `Overflow`.
  Revisit: if fitting or STEP import needs a weight-ratio limit.
- Knots are a flat `Vec<f64>`, kept as given, compared exactly, never rescaled. Rejected: rescaling to [0, 1], which breaks a p-curve sharing its edge's parameter. Interior multiplicity is at most the degree, so a curve is always continuous. A knot at the last parameter belongs to the last non-empty span; every other knot to the span on its right.
  Revisit: if a task needs a discontinuous curve, which would be modelled as two curves.
- Clamped ends only, and unclamped input is refused with `NotClamped`, not converted. Rejected: converting in `KnotVector::new`, which needs knot insertion and the control points, so it is not a knot-vector operation. Conversion is already task 26.
  Revisit: task 26 adds a `NurbsCurve` constructor that takes unclamped knots and inserts into them.
- Degree is 1 to 25. Rejected: degree 0, a piecewise-constant curve that is not continuous; and a higher limit, since 25 is what OpenCascade allows and de Boor keeps its scratch arrays on the stack at that size.
  Revisit: if a caller needs more than 25.
- Knot magnitude is at most 2^20 (about 1.05e6), inclusive. `MAX_ANGLE` covers angles only, and a spline parameter is often a length: this fits arc length over a model of 1 km in millimetres, and a knot is then resolved to better than 3e-10. Rejected: no bound, which lets a parameter be stored too coarsely for a p-curve to follow its edge.
  Revisit: if models larger than a kilometre need arc-length parameters.
- `NurbsError` is the crate's own enum. Rejected: reusing `GeometryError`, whose variants (radius, angle, direction) do not describe knots and which would grow a variant per spline fault. Task 25 converts to `GeometryError` where it implements `Curve`.
  Revisit: task 25, if the conversion turns out lossy.
- Dimension: this PR has the 3D `NurbsCurve` on `Point3` only; de Boor itself is a private function generic over the dimension, so task 25's `NurbsCurve2` shares it. Rejected: a public generic curve (design.md), and a 2D type now, which would be unused code.
  Revisit: task 25.
- Basis functions are returned as `BasisValues { span, values }`, the `degree + 1` non-zero ones, by the recurrence in The NURBS Book (A2.2). Rejected: a full-length vector with zeros, which costs memory proportional to the control points for every parameter. They are not used to evaluate points.
  Revisit: if fitting wants the full row; build it from `first()` and `values`.
- The test uses a looser bound (1e-13, not 1e-14) for the rational arc at 3.13 rad, where the middle weight is cos(1.565), about 1/1000. De Boor in affine form measured about 1e-14 near 3.14; an arc closer to pi is worse conditioned by construction.
  Revisit: if task 25 finds the arc's derivatives need a tighter evaluation near pi.
- `KnotVector` stores its domain when it is built, where an empty domain is refused as `NotClamped`. Rejected: building it on each `domain()` call with a fallback range, which would return a wrong domain silently if the clamping check ever changed.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/84; crates/nurbs/src/curve.rs:22-43 (points and weights kept as a pair, weights positive); crates/nurbs/src/deboor.rs:33 (evaluate, affine de Boor); crates/nurbs/src/knots.rs:7 (MAX_DEGREE 25); crates/nurbs/src/knots.rs:17 (MAX_KNOT 2^20); crates/nurbs/src/knots.rs:29 (stored domain); crates/nurbs/src/knots.rs:107 (NotClamped); crates/nurbs/src/knots.rs:238 (basis functions, algorithm A2.2); crates/nurbs/src/error.rs:6 (NurbsError); crates/geometry/src/parameter_range.rs:29 (MAX_ANGLE); crates/nurbs/tests/curve.rs:330 (1e-13 near pi); docs/design.md:462-463 (degree 25, the OpenCascade limit); docs/design.md:1090 (Piegl and Tiller, The NURBS Book). The rejected options are the author's own, no source.
