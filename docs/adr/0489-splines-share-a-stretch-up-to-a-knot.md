# 489. A knot bounds a shared stretch if the curves are one beside it

Status: accepted, 2026-12-29.

## Context

ADR 0426 bounds a shared stretch by ends of open curves alone. A spline can also start or stop running along another curve at a knot, where one polynomial gives way to the next. Pairs that may do so were refused with `UnsupportedCurve`. Open: what tells such a stretch from a shallow crossing beside two knots, and how long copies are settled without halving them to the end.

## Decision

- A knot, the seam of a closed spline, or a place where it goes straight back can bound a stretch too, if the curves are the same beside it: apart by rounding alone at more places of each pair of pieces than two plane curves of their degrees can meet in, and at nine at least.
- The rounding of the parameters counts here. If rounding could be over a 1,024th of the tolerance and the curves are apart by that much, the pair is refused with `BudgetExceeded`.
- This holds for sides of any length. A straight part that is cut into sides shorter than the tolerance is one stretch, from its first knot to its last.
- Stretches that go on into each other at a sharp corner are one.
- Each nearest point that this comparison looks for is a step of the search, so it ends with an answer or with `BudgetExceeded`. The strands and joins beside a knot are looked up in sorted lists.
- Two splines of one degree are first compared by their control points over matching parameters. A copy is settled at once, however long it is.

## Rejected

- Bounding a stretch only by ends: a spline with a straight part along an edge would share no stretch with it. The author's own.
- Letting any knot under the tolerance bound a stretch: two circles written as splines, one aside by twice the tolerance, then ran together beside their crossings, and the crossings were lost. The author's own.
- Bounding a stretch where the curves part by the tolerance: that place moves with the tolerance and is not where the curves change. The author's own.
- Passing over sides shorter than the tolerance when the curves are compared: a straight part made of such sides alone then came out as one point, and one that starts or ends with such a side was reported without it. The author's own.
- Going over all strands of a run for each pair of knots, uncounted: two tangled splines of 32 points then had no answer after 22 minutes. The author's own.
- Counting those steps without the sorted lists: pairs that are solved in a second would be refused. The author's own.
- Looking for knots that can be taken out of the spline, and leaving those aside: asking for curves that are the same to rounding already makes such knots harmless. The author's own.
- Showing by halving that two curves stay under a 1,024th of the tolerance apart up to a knot: a 3 m arc on its own circle then took more than a million steps. The author's own.

## Consequences

- `UnsupportedCurve` is left for other kinds of curve and for the pairs without a spline that ADR 0426 names.
- A spline fitted along another curve for a part of its way, but not to rounding, has a point there and no stretch (docs/enhancements.md).
- Two curves that part between two knots by no more than rounding may be are refused if that is over a 1,024th of the tolerance (docs/enhancements.md).
- A spline of 300 m and its copy moved by 1.5 times the tolerance have two crossings in the parts before and are refused with `BudgetExceeded` here. That is the one such pair known.
- Two splines that go to and fro hundreds of times inside one tolerance, or that share some 7,000 points at degree 9, are refused with `BudgetExceeded` (docs/enhancements.md).
- Revisit: if P5-38 needs stretches along fitted edges that are not the same to rounding; change `is_one` in crates/intersect/src/curve_curve/runs.rs. Cheap to reverse: it is private.

## Sources

- docs/plan.md, P5-36 and P5-38; docs/design.md, "Tolerance model".
- ADR 0426; crates/intersect/src/curve_curve/runs.rs and strands.rs.
