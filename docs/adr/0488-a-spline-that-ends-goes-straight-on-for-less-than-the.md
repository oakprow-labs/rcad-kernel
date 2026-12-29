# 488. A spline that ends goes straight on for less than the tolerance

Status: accepted, 2026-12-29.

## Context

The search for splines in crates/intersect/src/curve_curve/parts.rs refused every pair that meets at an end or a seam or may run together. ADR 0426 has rules for ends, but they use the whole line, circle or ellipse that goes on past an end, and a spline has none. Open: whether a curve that just ends beside another crosses it, what a seam does, and which shared stretches can be given before knots may bound them.

## Decision

- A curve that ends in a part goes on straight for less than the tolerance, if it is clear which way it then passes the other: the two part by the tolerance over the length of either, and it would not turn away first even if it bent on twice as fast as over its last quarter of a tolerance. If not, it counts up to where it was last a 1,024th of the tolerance to one side.
- The way it heads is taken from where it is a 1,024th of the tolerance from its end, so a few control points in one place there change nothing.
- A part with an end in it has its point at that end, as in ADR 0426.
- If either curve is all less than the tolerance from the other, all their points are touches, as in ADR 0426, however long the two are.
- A spline whose ends are less than the tolerance apart is closed, and those ends are its seam. Pieces are joined over it, so a meeting at a seam is one point.
- A stretch is bounded by ends of open curves, or is all of a closed one, as in ADR 0426. A seam cuts a stretch and does not bound it.
- A part of a spline is shorter than the tolerance if all of it is less than that from both its ends, by the bound over its pieces.
- A run that is not bounded by ends is refused with `UnsupportedCurve` if two of its knots, seams, ends or places where a spline goes straight back are the tolerance or more apart, because it may be a stretch up to one of them. The whole run is judged, what lies between ends included. The third part answers those.

## Rejected

- Counting every place where a spline hardly moves as a place that can cut a stretch, a tight bend included: such a place could stand for a real end of the other curve, and one arm's stretch beside the bend was lost without an error. The author's own.
- Judging from the curvature at an end whether the curve turns away: control points in one place make it zero or without bound. The author's own.
- Judging how long a part of a spline is by its two ends and its middle, as for an arc: a figure eight that starts at its crossing has all three in one place, and its overlap with a copy was lost. The author's own.
- Judging only the places past the ends that bound a run: two short pieces can make a stretch together, and one of 1.25 tolerances then came out as a point. The author's own.
- Giving a point where a run may be a stretch up to a knot: the shared part would be missing without a word. The author's own.

## Consequences

- One more thing about the contact rests on samples: on which side a curve was last, if it ends on the other with no clear way through, among 64 places. One that weaves between them inside the tolerance can have the wrong contact (docs/enhancements.md).
- Where the parts of two arms beside a bend far tighter than the tolerance begin and end depends on where the spline is cut into pieces, and so on its knots. A stretch there can be a touch or the other way round (docs/enhancements.md).
- A stretch between ends is refused too if the curves stay near each other up to a knot past those ends.
- A curve that crosses itself has `Tangent` points at the crossing with its own copy, as either curve is all within the tolerance of the other.
- `UnsupportedCurve` is left for pairs that may run together up to a knot, for other kinds of curve, and for the pairs without a spline that ADR 0426 names.
- Revisit: if a caller needs the contact at an end that weaves inside the tolerance; bound the way to the other side in `last_aside` in crates/intersect/src/curve_curve/crossings.rs by halving, as in strands.rs. Cheap to reverse: it is private.

## Sources

- docs/plan.md, P5-36 and P5-38; docs/design.md, "Tolerance model".
- ADR 0426; crates/intersect/src/curve_curve/crossings.rs, meeting.rs, runs.rs and track.rs.
