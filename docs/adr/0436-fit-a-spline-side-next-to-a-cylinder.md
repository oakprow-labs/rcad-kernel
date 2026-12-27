# 436. Fit the p-curve of a spline side next to a cylinder, arc by arc

Status: proposed, 2026-12-26.

## Context

P4-26a: a spline side of a revolved body meets a `Cylinder` in a circle. The cylinder takes the angle as its parameter. The spline side takes the parameter of the circle's spline, which `AngleMap` relates to the angle and which is only once differentiable where arcs meet (ADR 0123).

## Decision

- The shared edge stays an exact `Circle`. The p-curve on the spline side is fitted to `AngleMap::parameter_at`, with `v` the end of the surface.
- One fit for each arc of the angle map, joined with `NurbsCurve2::join`, so there is a knot of full multiplicity at each join. The bound is the largest of the arcs' bounds.
- The fit asks for a hundredth of the linear tolerance, or 4 times the gap between circle and surface if that is more, with at most 600 interior knots an arc. If that is out of reach, it asks once for the next `f64` below 10 times the linear tolerance, with the default limits.
- The edge stores `bound.next_up()` only when the bound is the linear tolerance or more.
- The code is private to `kernel`, which now depends on `fit`. A fit that fails is `RevolveError::Side` with `ConstructError::Fit`.

## Rejected

- Making the whole revolution splines, which gives up exact cylinders (docs/plan.md, P4-26a).
- One fit over the whole circle, which has no break where the map's second derivative jumps (ADR 0123).
- The default limit of 1,000 knots for the aim: a full turn then took over two minutes at some radii (the author's own, measured).
- Always asking for 10 times the tolerance, which would not aim far inside it (the author's own).
- Storing the bound whenever it is over the aim: a value under the session's tolerance changes nothing in the check (the author's own).
- A public function in `construct` for the rim, which adds a public name (the author's own).

## Consequences

- A radius very large against the tolerance stores a tolerance, and can take some seconds (docs/enhancements.md).
- Cone, sphere and torus sides of P4-27 use the same fit once they are marked as taking the angle.

Revisit: if the fit's cost or the stored tolerance matters, or P4-27 needs another aim; change `AIM`, `OVER_GAP` and `AIM_KNOTS` in crates/kernel/src/rim.rs, or the bound in `fit`. Cheap: no caller's code changes.

## Sources

docs/plan.md (P4-26a, S7); docs/adr and docs/decisions.md, PR #123; crates/nurbs/src/angle_map.rs; crates/fit/src/pcurve_fit.rs (`fit_pcurve`); crates/nurbs/src/join.rs.
