# 487. Splines meet other curves by bounded halving

Status: accepted, 2026-12-29.

## Context

ADR 0426 solves lines, circles and ellipses of one plane or cylinder in closed form and refuses splines. A spline has no equation to solve against another spline. It can also cross itself, go straight back, or bend far more tightly than the tolerance. Open: how the search can promise that it misses nothing, what tells a crossing from a touch where a side is not clear, what happens when the search cannot settle a pair, and what is refused as long as ends and shared stretches are not solved. This is the first of three parts: points away from the ends of both curves.

## Decision

- A pair with a spline has its own search. Pairs without one keep the solution of ADR 0426.
- Each curve is cut into pieces that turn by under a seventh of a radian to either side of their middle, by the bounds on its derivatives. A piece shorter than a 1,024th of the tolerance is not cut again, so a cusp or a place where the curve stands still is allowed.
- Pairs of pieces are halved. Over a parameter step `h` a curve is within `|C''| h^2 / 8` of its chord, so the chords bound the distance from above and below. A tile is near all along, near nowhere, or halved. What is left is as short as a 1,024th of the tolerance or known to rounding, and its least or greatest distance is solved for.
- The place of a piece nearest a point is found by Newton steps inside a bracket. A step that is not at most half as long as the one before is replaced by halving the bracket.
- Rounding is taken as 2^-48 of the distance from the origin. That of a parameter, 2^-52 of it times the speed, is kept apart from it.
- Where two pieces are near each other and either rounding is a sixteenth of the tolerance or more, the pair is refused with `BudgetExceeded`, as `intersect_curve_surface` does where no parameter is near enough to a crossing.
- The pairs of parameters that are near make up parts. Pieces are joined where they meet at an end of a piece. Each part is one point. A spline that passes one place twice has two parts there, and two points.
- A point is `Transversal` if the curves cross in its part an odd number of times. On the edge of a part the curves are the tolerance apart, so whether that number is odd is the same for any two polygons that stay nearer to the curves than half that distance. It is counted on polygons within an eighth of it. No direction at a nearest point is used, so neither the way a corner or a bend is written nor the parametrisation of either curve matters.
- The signs of that count are exact, by `numeric::orient2d`. A corner of one polygon that is in line with a side of the other is settled as if the first curve were moved by a step `(e, e^2)` with `e` as small as it takes. A cylinder is laid flat with its angles as shares of a turn on a grid of 2^-52, so that a whole turn is exact.
- A crossing is placed where the curves cross, and a touch where they are furthest past each other or nearest.
- Curves off the surface cross where they do as seen square to it, on a cylinder too. The exception of ADR 0426 for two sections that keep to one plane does not apply to splines.
- More than about a million steps give `BudgetExceeded`. The first pass, which holds every piece of one curve against every piece of the other, is not counted.
- What this part does not solve is refused with `UnsupportedCurve`, and never left out or given as a point alone. An end of either curve, or the seam of a closed one, that is less than the tolerance from the other curve is refused before the search. A part is refused if it holds two breaks that are the tolerance or more apart: knots, or places where a spline stands still. Without an end in it, a shared stretch can only lie between two of those.
- The test that held the place of splines by expecting `UnsupportedCurve` is replaced by one that checks the same pair's answer and that a curve of an unknown kind is still refused (docs/test-changes.md).

## Rejected

- Measuring a spline against the plane or cylinder through a line or a circle, with the search of `intersect_curve_surface`: it does not serve two splines or an ellipse on a plane. The author's own.
- Sampling both curves and refining the nearest places: it cannot promise to find a shallow crossing. ADR 0426 rejected it for the same reason.
- Telling a crossing by the side of the other curve on which the walked one comes and goes, from the direction of the piece at the nearest point, or of the two pieces at a corner: at a corner made of several control points that is one arm's direction or a tiny leg's, and it gave wrong contacts that depended on how the other curve was written. The author's own.
- Following the curve that goes straight back, and refusing the pair if both do: it settled cusps but not tight bends, and refused pairs that have an answer. The author's own.
- Polygons nearer than a 256th of the tolerance: no answer changed, and two circles of 100 mm, 2 tolerances apart, were then refused for the number of steps. The author's own.
- Counting a corner in line with a side as on a fixed side of it: the curve then crosses in at a corner that it only touches. The author's own.
- Dropping a crossing if the curves are the tolerance or more apart at its two parameters: over sides of 100 m the place along them is known to no better than that, and one crossing of a pair was lost. Only how far they are apart square to the surface counts. The author's own.
- Counting the rounding of the parameter in every distance: clean crossings of fast splines then came out as touches or were lost. The author's own.
- Refusing at a 1,024th of the tolerance instead of a sixteenth: a 10 m spline over one unit of the parameter at 10,000 would be refused, and it is solved right. The author's own.
- Counting the first pass in the step limit: splines of more than about a thousand pieces each would then be refused, though they are solved in seconds. The author's own.
- Taking every Newton step that stays inside the bracket: twice the radius of a bend from its centre the steps go to and fro and hardly get shorter, so a line that starts there practically never got an answer. The author's own.
- Halving with no limit: curves the tolerance apart all along a bend never settle. The author's own.
- Giving the points of a pair and leaving out those at ends until the next part: a caller could not tell that something is missing. The author's own.
- Judging in this part whether a shallow crossing over two knots is a shared stretch: that rule belongs with the stretches it bounds, in the third part. The author's own.

## Consequences

- No crossing rests on samples, and the contact at corners, cusps, tips, loops and hairpins needs no rule of its own.
- One thing about the contact does rest on samples: how near two curves off the surface by different amounts get along it, at three places of each pair of pieces. A curve that weaves between them inside the tolerance can have the wrong contact (docs/enhancements.md).
- Beside a bend tighter than the tolerance a distance can come out up to 1% too long, so a gap just under the tolerance can count as over it (docs/enhancements.md).
- Where in a part a touch is placed starts from 64 places.
- docs/design.md names Simulation of Simplicity as a reserve for ties that nothing uses yet. This is its first use.
- Curves that bend and stay about the tolerance apart for a long way are refused, in up to a second beside a circle and up to about six seconds for two splines in a release build. At a size of 10 m two splines are refused up to about 50 times the tolerance apart (docs/enhancements.md).
- Splines that run fast over their parameter far from 0, and curves further than 176 km from the origin at 1e-5 mm, are refused where they are near the other curve (docs/enhancements.md).
- The step limit does not bound the time for splines of thousands of pieces.
- A crossing so shallow that it takes in two knots is refused until the third part.
- Revisit: when the last part of P5-36 takes the pairs without a spline that are still refused; send them to `parts::meet` in crates/intersect/src/curve_curve/parts.rs, which already takes circles and ellipses as they are. Cheap to reverse: it is private.
- Revisit: if real edges reach the step limit; compare the curves at matching places in crates/intersect/src/curve_curve/strands.rs, which leaves an error that falls as the cube of the step.
- Revisit: if real splines are refused for the rounding of their parameters; search over a parameter that starts at 0 in each piece, in crates/intersect/src/curve_curve/track.rs. Cheap to reverse: it is private.

## Sources

- docs/plan.md, P5-36 and P5-38; docs/design.md, "Tolerance model" and "Numeric foundations".
- H. Edelsbrunner and E. P. Muecke, "Simulation of Simplicity: A Technique to Cope with Degenerate Cases in Geometric Algorithms", ACM Transactions on Graphics 9(1), 1990, https://doi.org/10.1145/77635.77639, as docs/design.md cites it.
- ADR 0059, for `orient2d`; ADR 0426; crates/intersect/src/curve_curve.rs and crates/intersect/src/curve_curve/carrier.rs.
- crates/intersect/src/error.rs, `BudgetExceeded` and `UnsupportedCurve`.
- crates/nurbs/src/bounds.rs, `derivative_bounds`.
