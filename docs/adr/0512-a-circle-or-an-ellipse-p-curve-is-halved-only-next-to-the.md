# 512. A circle or an ellipse p-curve is halved only next to the point

Status: accepted, 2026-12-31.

## Context

Booleans with round rims on one flat face took up to 75 s a call at 1000 mm per unit. Nearly all of it was `locate_in_face` halving every circle p-curve all round to half the tolerance, once for each point.

## Decision

When `locate_in_face` flattens a `Circle2` or an `Ellipse2` for a point `q`, a piece from `a` to `b` over the parameters `t0` to `t1` stays a chord if `|q - a| + |q - b|` is strictly more than `speed * (t1 - t0) + slack`. `speed` bounds how far the curve moves per radian. The arc and its chord then lie in an ellipse with foci `a` and `b` that leaves `q` out, so a ray from `q` crosses both with the same parity. `slack` is `8 * ParameterRange::MAX_ANGLE * EPSILON` of the curve's size, which covers a parameter one rounding off its piece. The shortcut is off for curves of size 1e300 or more, so no overflow error is lost. Other p-curves are flattened as before.

## Rejected

- A bounding box of the face, to prove a point outside (suggested by the task): the costly points are on or in the face.
- Testing each repeated point once, or stopping at the first gap of the tolerance or more (suggested by the task): the first saves at most about half, and the second could hide a later error.
- Fewer rim pieces or a coarser deviation (excluded by the task): it can change answers.
- Keeping one flattened polyline for each face and refining it next to each point (the author's own): it still walks hundreds of thousands of segments for each point.
- The same shortcut for spline p-curves from their control points (the author's own): left for later, as it has not been measured.

## Consequences

- The slow pair takes about 0.02 s a call at 1 mm per unit and 0.11 to 0.19 s at 1000 mm.
- Every caller of `locate_in_face` gains, not only booleans.
- A new analytic p-curve type gets no shortcut until it is added to `arc_of`.
- Revisit: spline p-curves measure as slow; add their bound next to `arc_of` in crates/kernel/src/locate.rs. Cheap to reverse: no public name or format depends on it.

## Sources

- crates/kernel/src/locate.rs: `refine`, `clear_of`, `arc_of`.
- crates/geometry/src/circle2.rs, ellipse2.rs and parameter_range.rs (`MAX_ANGLE`).
- docs/enhancements.md, the entry that PR #508 added on slow round rims.
- The region and parity argument is the author's own.

Edit (2026-12-31): PR #PRNUM measured spline p-curves and adds the bound that was left for later here.
