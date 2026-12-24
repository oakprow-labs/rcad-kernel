## PR #186 — 2026-12-13

P4-9 part 2, planar profiles: signed area and orientation.
- Area from the p-curves: closed forms for lines and circles, Gauss-Legendre per knot span for splines (`max(16, degree)` points, nodes computed by Newton on the Legendre polynomial). Rejected: the control polygon's area, which is not the curve's. Exact for polynomial splines; rational ones and perimeters are approximate, logged in enhancements.md.
- "Too small to have a sign" refuses `|A| < perimeter * linear`; equal is accepted, as `Tolerance::is_zero` does. Rejected: also refusing equality.
- A loop the wrong way round is reversed; lines and circles take the negated domain `[-b, -a]`, so the point at `-t` is the original's at `t`. Rejected: the same domain, which rounds `a + b` into every point. Splines use `NurbsCurve::reversed` on their own domain (P4-2).
Revisit: if spline loops near the threshold come out with the wrong sign; replace `measure_spline` in crates/construct/src/profile.rs with adaptive quadrature or Bezier closed forms. Moderate: the tests pin the rule, not the rounding.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/186; crates/construct/src/profile.rs:586 `measure_spline`; :613 Gauss-Legendre nodes by Newton; :236 threshold `area.abs() >= perimeter * tolerance.linear()`; :656 `reverse_curve`; crates/numeric/src/tolerance.rs:144 `Tolerance::is_zero`; crates/nurbs/src/reverse.rs:62 `NurbsCurve::reversed`; crates/construct/src/error.rs:68 `AreaTooSmall`; docs/enhancements.md:2001 (spline area by quadrature). The rejected control-polygon area, refusing equality and the same reversed domain are the author's own, no source.
