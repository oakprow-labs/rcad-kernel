## PR #88 — 2026-12-12

Task 25, `nurbs`: rational derivatives, `impl Curve` and `impl Curve2`, `NurbsCurve2`.
- `NurbsCurve2` is a separate public type; it and `NurbsCurve` each wrap a private `Core<P, N>` holding knots, points and weights, so checks, de Boor and derivatives exist once. Rejected: one generic public type, which would let a parameter-space curve pass for a model-space one; a doctest that fails to compile shows a `NurbsCurve2` is not a `Curve`.
  Revisit: if a third dimension is wanted (a 4D homogeneous form for export, say); it is another `Coords` impl, still private.
- Rational derivatives use the quotient-rule recurrence on the homogeneous curve, to `MAX_DERIVATIVE_ORDER` (16) for every degree. The homogeneous derivatives come from differenced control points, evaluated with lower-degree basis values. Rejected: a degree-based cap, since rational derivatives do not vanish above the degree. Measured against exact rational arithmetic on the same data, every order to 16 on the arc is within 8e-15; at a weight ratio of 1:1e4, order 2 is within 7.4e-16 of the closed form.
  Revisit: if a caller needs a derivative of a high-degree curve faster than O(p^2 + order^2) per call.
- Before forming the homogeneous points, the local weights are divided by their largest and the local points are taken relative to the first. Neither changes a derivative. Rejected: the stored weights and points as they are, whose products can overflow or underflow where the curve itself is fine.
  Revisit: if a test finds a curve whose derivatives differ measurably between the two.
- The point reported with derivatives is always de Boor's, from the span `find_span` picks, so it matches `evaluate` bit for bit from either side; only the derivatives use the requested side's span. Rejected: the point from the homogeneous form or from the sided span, which differ from `evaluate` by rounding and fail the contract's exact check.
  Revisit: none expected; the curve is continuous.
- Every distinct interior knot is a break, whatever its multiplicity. `Before` at a knot uses the span ending there. Rejected: testing whether a knot is removable and leaving it out, which makes the break list depend on a tolerance.
  Revisit: if many removable knots make break-driven work slow; remove them at import (enhancements.md).
- `NurbsError` reaches `GeometryError` through a private `EvalError` with two variants, out of domain and overflow, the only failures evaluation has; it converts losslessly into both public errors. Rejected: `impl From<NurbsError> for GeometryError`, which would have to map construction faults (knots, weights, counts) to variants that do not describe them, or add spline variants to `GeometryError`.
  Revisit: if a trait method ever needs to report a construction fault, add a `GeometryError` variant then.
- `NurbsCurve::bounding_box` is the box of the control points, which holds the curve because weights are positive. Rejected: sampling, which can miss an extreme; and an exact box from Bezier pieces, which needs task 26's knot insertion.
  Revisit: task 26 (enhancements.md).
- The shape checks run to order 6 on NURBS curves. Rejected: order 8 or more, where on short rational pieces the finite difference is less accurate (1.8e-7) than the derivative it checks (1.5e-15 from exact). Higher orders are tested against closed forms.
  Revisit: if `shape-checks` gains a higher-order stencil.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/88; crates/nurbs/src/curve2.rs:44 (NurbsCurve2) and :24 (compile_fail doctest); crates/nurbs/src/curve.rs:37 (NurbsCurve); crates/nurbs/src/shared.rs:97 (Core) and :43 (Coords); crates/geometry/src/derivatives.rs:8 (MAX_DERIVATIVE_ORDER); crates/nurbs/src/shared.rs:212 (derivatives); crates/nurbs/src/shared.rs:12 (EvalError) with its From impls at :20 and :31; crates/nurbs/src/curve.rs:206 (breaks) and :210 (bounding_box); crates/nurbs/src/knots.rs:222-226 (Before at a knot); crates/nurbs/tests/derivatives.rs:291 (blossoms, Ramshaw, The NURBS Book ch. 3); docs/enhancements.md:1210 (tighter NURBS box). The rejected options are the author's own, no source.
