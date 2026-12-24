# 381. Bound the partial derivatives of a spline surface from its control net

Status: accepted, 2026-12-24.

## Context

Plan task S7 returns a bound on a p-curve's 3D error. Between samples it needs bounds on the partial derivatives of the surface, up to the fourth. This is slice 2 of 6. It follows slice 1, which gives the same bounds for curves. The public name and the fixed table are the owner's to approve with this PR.

## Decision

- **`NurbsSurface::derivative_bounds` returns `[[f64; 5]; 5]`.** The name is the same as on curves. Entry `[i][j]` bounds the partial taken `i` times in `u` and `j` times in `v`, for `i` and `j` from 0 to 4 each. Entry `[0][0]` bounds the distance from the origin.
- **The method is slice 1's, in two parameters.** The control net is differenced in `u` and in `v`, and Leibniz's rule in each parameter allows for the weights.
- **All 25 entries are filled**, so mixed partials go up to total order 8. S7 needs only total order 4 or less.
- **Curves and surfaces share the setup and the differencing.** Each has its own loop for the quotient.
- **One bound for the whole surface.** With uneven weights it is looser than on a curve. The measurements are in docs/enhancements.md, "Derivative bounds are loose with uneven weights".
- **The bounds hold to rounding, and the rustdoc says how much.** The caller adds its own allowance, as for curves.

## Rejected

- Orders 0 to 3, as on the parked branch (commit 2bf3198). S7's error term between samples needs the fourth.
- One net for both, with a curve as a surface of one column, as on the parked branch. The second direction would have degree 0, which `KnotVector` refuses.

The rest are the author's own.

- `partial_bounds`, which breaks the pair with `derivatives` and can be read as incomplete bounds.
- Sampling the partials. The largest sample is below the true maximum.
- Bounding only the curves at constant `u` and `v`, each with its own `derivative_bounds`. That says nothing about mixed partials.
- Filling only the entries up to total order 4, as `SurfaceDerivatives` does. The other ten would hold a value that is not a bound.
- A struct with an accessor, as `SurfaceDerivatives` is. The table is always full, and callers index it by order.
- Bounds over a part of the surface, which are tighter. Put off, not refused: docs/enhancements.md, the same entry.

## Consequences

- The table cannot grow without breaking callers.
  Revisit: if a caller needs a higher order; add a second method that takes the order, which breaks nobody, or make a breaking change to this one.
- Weights far apart give `NurbsError::Overflow` sooner than total order 4 alone would, because entry `[4][4]` has to fit too. For example, one test patch with one corner weight at 1e-37 of the others has bounds, and at 1e-38 it has none, though its entry `[4][0]` would still fit. Where that happens depends on the surface's size, degrees and spans as well.
  Revisit: if a real surface overflows only above total order 4; add a second method that takes a total order. Cheap.
- On surfaces with uneven weights, S7's fits take more samples than they need. The result stays correct.
  Revisit: if those fits take too many samples; add a second method, for a range, in crates/nurbs/src/bounds.rs. Cheap.
- `speed` in crates/kernel/src/locate_spline.rs still works out its own bound on the first partials (PR #340).
  Revisit: when that file is next changed; use `derivative_bounds` there, and check its tests, as the values differ. Cheap.

## Sources

- Task S7 in [docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/plan.md).
- [crates/nurbs/src/bounds.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/nurbs/src/bounds.rs): `NurbsSurface::derivative_bounds`, `longest_partials`, `differentiate`. `KnotVector` refuses degree 0 in crates/nurbs/src/knots.rs. `SurfaceDerivatives` is in crates/geometry/src/derivatives.rs.
- The parked branch: [gpullela/pcurve-at-parameter](https://github.com/oakprow-labs/rcad-kernel/tree/gpullela/pcurve-at-parameter), commit [2bf3198](https://github.com/oakprow-labs/rcad-kernel/commit/2bf31985ce448cbf8d095e07889ee1a19a06c604).
- [PR #340](0340-spline-faces-reuse-point-in-face-rules.md), for `speed`.
- Piegl and Tiller, *The NURBS Book*, ch. 3.3 (control points of derivatives) and ch. 4.5 (partials of a rational surface), listed in [docs/design.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/design.md). Cited from memory and not opened for this PR.
- Looseness and rounding were measured with throwaway programs, rounding against the same formula in double-double arithmetic: 246,000 random surfaces, and a search for the worst case. They are not in the repository.
- No other kernel was consulted.
