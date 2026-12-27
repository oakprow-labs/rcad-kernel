# 380. Bound the derivatives of a spline curve from its control points

Status: accepted, 2026-12-24.

## Context

Plan task S7 returns a bound on a p-curve's 3D error, not the largest sampled error. Between samples it needs bounds on the derivatives of the shapes, up to the fourth. This is slice 1 of 6: spline curves, in space and in the plane. The two public names are the owner's to approve with this PR.

## Decision

- **`derivative_bounds`, on `NurbsCurve` and `NurbsCurve2`, returns `[f64; 5]`, orders 0 to 4.** S7's error term between samples needs the fourth derivative.
- **The bounds come from the control points of the derivatives, with the quotient rule for the weights.**
- **The control points are taken relative to the middle of their box.** Moving a curve then leaves its derivative bounds alone.
- **One bound for the whole curve.** With uneven weights it is loose: 2.0, 3.5, 5.9 and 10 times the largest derivative of orders 1 to 4 on a full circle.
- **The bounds hold to rounding, and the rustdoc says how much.** The caller adds its own allowance.
- **Weights too far apart are `NurbsError::Overflow`.** For a line with weights 1 and `w`, the fourth bound is the true maximum, and at `w = 1e-77` no `f64` holds it.
- **The code is for curves only.**

## Rejected

- Orders 0 to 3, as on the parked branch (commit 2bf3198). Widening the array later breaks callers.
- A `#[non_exhaustive]` struct with a field for each order. It could grow, but the callers' formulas index by order. The author's own.
- The largest of many samples. It is below the true maximum. The author's own.
- Absolute coordinates. They make a rational curve's bounds grow with its distance from the origin, and lose digits far out. The author's own.
- Bounds over a range of the curve, which are tighter. Put off, not refused: docs/enhancements.md, "Derivative bounds are loose with uneven weights".
- An allowance for rounding inside the function. It would make the orders above the degree of a polynomial curve positive instead of exactly 0. The author's own.
- The crate's wider numbers (crates/nurbs/src/wide.rs) for weights far apart. They cannot make the answer fit in an `f64`. The author's own.
- One net for curves and surfaces, as on the parked branch. Its second direction would be unused until slice 2.

## Consequences

- The array cannot grow without breaking callers.
  Revisit: if a caller needs order 5 or more, such as the quintic Hermite form, which needs order 6; add a second method, or make a breaking change to this one.
- With uneven weights, S7's fits take more samples than they need. The result stays correct.
  Revisit: if S7's fits take too many samples; add a second method, for a range, in crates/nurbs/src/bounds.rs. Cheap.
- Every caller that needs a strict bound allows for rounding itself.
  Revisit: if a second caller needs the same allowance; add it in `derivative_bounds`. That changes returned values, not the signature.
- Slice 2 has to add differencing in two directions.
  Revisit: in slice 2, in crates/nurbs/src/bounds.rs. Cheap.

## Sources

Lines are as of 712e7d2.

- Task S7 in [docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/712e7d2f183d9111edc41c2ca3779a0e20d26271/docs/plan.md).
- [crates/nurbs/src/bounds.rs](https://github.com/oakprow-labs/rcad-kernel/blob/712e7d2f183d9111edc41c2ca3779a0e20d26271/crates/nurbs/src/bounds.rs): line 28 (the bound), 73 (the middle of the box), 90 (differencing), 149 and 158 (the two methods).
- The parked branch: [gpullela/pcurve-at-parameter](https://github.com/oakprow-labs/rcad-kernel/tree/gpullela/pcurve-at-parameter), commit [2bf3198](https://github.com/oakprow-labs/rcad-kernel/commit/2bf31985ce448cbf8d095e07889ee1a19a06c604).
- Piegl and Tiller, *The NURBS Book*, ch. 3.3 (derivatives of a B-spline curve) and ch. 4.3 (derivatives of a rational one), listed at [docs/design.md:1003](https://github.com/oakprow-labs/rcad-kernel/blob/712e7d2f183d9111edc41c2ca3779a0e20d26271/docs/design.md?plain=1#L1003). Cited from memory and not opened for this PR. The recurrence for the bound follows from those two.
- Tightness and rounding were measured with throwaway programs, rounding against the formula in exact fractions. They are not in the repository.
- No other kernel was consulted.
