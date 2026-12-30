# 492. Circles and ellipses without a closed form are searched as splines are

Status: accepted, 2026-12-29.

## Context

ADR 0426 refused two ellipses on a plane, two ellipses of a cylinder where the one followed stays within the tolerance of the other's plane, and circles or ellipses that do not go round their cylinder. ADR 0487 to 0489 built a bounded search for pairs with a spline that takes circles and ellipses as they are.

## Decision

- These pairs go to `parts::meet`. Pairs with a closed form, two curves taken for one among them, keep it.
- The searched pairs follow the rules of ADR 0487 to 0489: each curve is measured to the other itself, an end goes on straight for less than the tolerance, and a pair the search cannot settle is `BudgetExceeded`.
- Two ellipses that are not taken for one and stay within the tolerance all round have a stretch all round.
- Two flat ellipses crossed at right angles have a point for each pass, also where the four are closer together than the tolerance.
- Of three or more crossings of two circles or ellipses in one part, the point is at the middle one, counted from where the part starts. They are found as sign changes of the side of the other curve among 64 places. The crossings of the helper polygons are only right in their number.
- Loops on a cylinder are searched in the same way.

## Rejected

- A second closed form for two ellipses, from the quartic of two conics: it does not cover curves off the surface by different amounts, and the search already exists. The author's own.
- Keeping loops refused: the search takes them, and nothing of P5-36 is then left. The author's own.
- The first crossing the polygons give, as for splines: the point of three crossings then moved with the seam. The author's own.
- The middle of the polygons' crossings: where the curves are nearly one there are many that are not crossings of the curves. The author's own.
- Changing the choice for splines too: their answers are on dev and this task keeps them. The author's own.

## Consequences

- `UnsupportedCurve` from `intersect_curve_curve` covers only curves of other kinds.
- Large pairs that stay within a few tolerances of each other for a long way are `BudgetExceeded` (docs/enhancements.md).
- Three crossings closer together than a 64th of their part can be found as one, and another of them reported.
- Revisit: if a caller needs the large near-equal pairs answered; bound the distance from an ellipse in closed form in crates/intersect/src/curve_curve/strands.rs. Cheap to reverse: it is private.
- Revisit: if the point of three crossings must be the same for splines; drop the spline exception in `Parts::point` in crates/intersect/src/curve_curve/meeting.rs. It changes answers of spline pairs.

## Sources

- docs/plan.md, P5-36.
- ADR 0426, 0487, 0488 and 0489.
- crates/intersect/src/curve_curve/carrier.rs, parts.rs, meeting.rs and crossings.rs.
