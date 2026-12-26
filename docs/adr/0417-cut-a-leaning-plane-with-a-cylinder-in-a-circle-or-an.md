# 417. Cut a leaning plane with a cylinder in a circle or an ellipse

Status: accepted, 2026-12-25.

## Context

P5-13 asks for the circle and the ellipse in closed form, cut to the patches, with "square" decided by a distance as "parallel" is. Part 1 solved two planes and a plane along a cylinder's axis, and refused a leaning plane.

## Decision

`T` is the linear tolerance, `a` the angle between the plane's normal and the cylinder's axis, `r` the radius.

- A plane not along the axis by part 1's rule gives one circle or one ellipse, with contact `Transversal`.
- It is square if `2 r sin a < T`. It then gives the circle of radius `r` square to the axis, with the cylinder's `u` as its parameter, at the height where the plane crosses the axis. The cut reaches `r tan a` above and below that height. While it reaches the cylinder's heights (`<=`, plus rounding) the circle is held at the nearest of them; otherwise the result is empty.
- Otherwise it is the ellipse with radii `r / cos a` and `r`, centred where the plane crosses the axis, turning as `u` does.
- Each bounded coordinate, two of the plane and the height of the cylinder, is one cosine wave, so the ends of the arcs are found in closed form. An arc ends at the end of a patch itself.
- Rounding, with `w = 64 EPSILON size / cos a` at most `T`, `c = r sin^2 a` for the circle of a tilted cut and 0 for an ellipse, `s = min(w + c, T)`, `p = min(s, T / 2)` and `g = min(16 EPSILON size + c, p)`:
  - a conic that goes past an end of a patch by no more than `p` (`<=`) is not cut there;
  - one that stops short of it by no more than `s`, or comes into it by no more than `g` (`<=`), touches it in a point, the farthest it goes;
  - where two cuts are less than `T` apart, the conic may be `max(p / 4, g)` outside and still count as inside.
- The cylinder's `u` is cut at its ends, with the rounding of a turn only.
- A part shorter than `T` is an isolated point. A curve whose ends are less than `T` apart is closed.
- P-curves come from `intersection_pcurve`. An ellipse that goes past the cylinder's heights by more than rounding is fitted on a taller cylinder and its `v` drawn in (ADR 0406, edit).
- An ellipse with parts inside the patches and `64 EPSILON (distance of its centre from the origin + r / cos a) >= T` is `ToleranceNotMet`.
- A held circle whose tilt is within about one part in a million of the limit, `2 r sin a` just under `T`, can be `ToleranceNotMet` after the shapes are moved, because rounding puts the bound of its p-curve over `T`.
- A cylinder shorter than `T` is refused only for a plane under 45 degrees from its axis. A circle or an ellipse on a radius under `T` is `UnsupportedSurface`.

## Rejected

- An angle to decide "square" (docs/plan.md, P5-13 asks for a distance).
- `r sin a < T`, over the radius. The author's own.
- A circle only where its own height is in the cylinder. The author's own: a plane just off square still cuts there.
- Numerical search or sampling for the ends of arcs. The author's own.
- Cutting to patches widened by `T`. The author's own, as part 1.
- One break at the farthest point for an end within `w` of it, with each interval judged at its middle. The author's own, which this branch did until review: for a plane near the axis curves left a patch by more than `6 T` or lost most of their length.
- Breaks `w` past the end for every arc (suggested in the review of this branch). It moves the ends of long flat arcs, by hundreds of millimetres on a radius of 10 mm at a tilt of 1.1e-5 rad.
- Fitting the p-curve on the patch itself. The author's own, which this branch did until review: an ellipse from rim to rim was refused after some moves of the shapes.
- Clamping the p-curve's control values to the heights. The author's own: it changes the shape of the curve.
- A new exact curve type for the ellipse's p-curve. The author's own (docs/enhancements.md).
- Returning a very long ellipse whatever its rounding. The author's own.
- An empty result for a pair that is not solved (docs/plan.md, P5-13).

## Consequences

- No public name is added.
- A conic that misses a patch by more than rounding gives nothing, even within `T` of the plane, and the P5-11 checker then says `BranchMissing`.
- A conic that goes up to `T / 2` past the edge of a patch, where rounding is that large (a plane almost along the axis), is not cut there. The P5-11 checker rejects such a result, with `PcurveOutsideDomain` and `ErrorUnderstated`. The `error` of a curve is measured to the carriers, not to the patches, so it does not show how far past the edge the curve goes. This follows part 1's rule for lines (docs/enhancements.md).
- A point, or the end of another arc, can be within `T` of the end of an arc (docs/enhancements.md).
- A circle returned for a slightly tilted plane is off that plane by less than `T`: by up to `r sin a < T / 2` at its own height, and by up to `2 r sin a < T` where it is held at an end.
- An end of an arc is only as well placed as the edge it meets: along the side of its cylinder a long ellipse meets an edge at a very flat angle. Where the edge is within rounding of the farthest the ellipse goes, the result is a point, and millimetres of arc can be left out.
- Rounding grows with the distance from the origin of space, so a near miss within it can be touched 10 m out and not at the origin.
- With the default tolerance, tilts under about 4e-9 rad are refused for a radius of 2 mm with the plane 1 mm from the axis, and under about 1.4e-5 rad for a radius of 1e4 mm. Steep ellipses on large cylinders take seconds (836 knots, 5 s in a release build at `r` = 1e4 mm and 1.5 rad).
- Part 1 refused every cylinder shorter than `T` for a leaning plane. Planes nearer square than 45 degrees are now solved.

Revisit: if faces that miss by less than `T` lose their shared edge; widen the cuts in `crates/intersect/src/surfaces/arcs.rs` and `clip.rs` and clamp the p-curve. A few lines.

Revisit: if imported walls barely off the axis fail; give the p-curve exactly as a new 2D curve, or a line where an arc is straight to within `T`, in `crates/intersect/src/surfaces/plane_cylinder.rs`. A new curve type is public API and costly to undo.

## Sources

- docs/plan.md, P5-13; docs/design.md, "Numeric foundations".
- [ADR 0314](0314-intersection-checker-in-test-support.md), [ADR 0315](0315-intersection-result-holds-curves-and-points.md), [ADR 0393](0393-hold-a-fitted-p-curve-inside-its-surface-domain.md), [ADR 0406](0406-measure-the-closed-form-p-curve-of-an-intersection-curve.md); [ADR 0416](0416-intersect-planes-by-distances-over-the-patches.md) (part 1 of P5-13).
- docs/enhancements.md.
- No other kernel's code was read.
