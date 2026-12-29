# 426. Curve with curve takes the surface both curves lie in

Status: accepted, 2026-12-26.

## Context

P5-36 (docs/plan.md) asks where lines, circles, ellipses and fitted edges on a shared plane or cylinder cross, touch and overlap, for P5-37 and P5-38. This is the part for lines, circles and ellipses. Open: how the caller names the surface, what the answer holds, when two curves run together, how curves are judged that are each within the tolerance of the surface but not of each other, when curves that touch count as crossing, which pairs are refused, and how the answer is kept the same when the curves are swapped or moved.

## Decision

- `intersect_curve_curve(first, second, on, tolerance)` takes a `Plane` or a `Cylinder`, of which only the carrier counts. Both curves must lie in it as `intersect_curve_surface` judges that, else the answer is `CurveNotOnSurface {}`, which is `#[non_exhaustive]`.
- The answer is `Empty`, or `Found` with points and stretches together. A `CurveOverlap` has a range on each curve and `same_direction`. `Contact` is the one that the other intersections use.
- A stretch stays within the tolerance of the other's whole line, circle or ellipse, lies on the other curve, is not shorter than the tolerance on either, and is bounded by ends of open curves or is all of a closed one. The seam of a closed curve cuts a stretch and does not bound one, as in curve with surface. Every comparison is strict.
- One of the two curves is followed, and cut at its ends and at the places of the other's ends. Where two cuts are less than the tolerance apart both places are kept: the part is judged between the innermost, and each end of a stretch is the first of them where both curves are within the tolerance. In the gap that the ends of a closed curve leave, places are judged against its whole circle or ellipse.
- A place on a stretch, or less than the tolerance past its end on either curve, is no point of its own.
- Elsewhere there is one point for each part where the curves stay within the tolerance, at an end of a curve if there is one. It is `Transversal` if the curves cross an odd number of times in the part, else `Tangent`. A crossing counts if each curve reaches it or ends less than the tolerance short of it, whichever of the two is followed.
- A curve crosses the other only if it gets a 1,024th of the tolerance or more past it on each side. Less is a touch. At the largest size that design.md allows for a tolerance, 1e11 times it, a unit in the last place is a 65,536th of it, and the machine epsilon times that size is a 45,000th.
- If either curve is all within the tolerance of the other's whole line, circle or ellipse, every point is `Tangent`. Each curve is measured against the other in the same way.
- On a plane, crossings with circles and ellipses come from the solvers of P5-16. Two lines are solved directly: they cross where they do as seen square to the surface, if they are less than the tolerance apart there. Their nearest place in space is given apart from that, with no contact.
- Two circles or ellipses that go round a cylinder cross where they are at one height at the same angle about its axis, however steep they are and however far each is off the cylinder. If one stays within the tolerance of the other's plane all the way round, they cross as on that plane.
- The distance from a whole line or circle is made of two at right angles, one in the surface and one out of it. How great each gets over a part is known exactly. The part is under the tolerance if the two greatest values together are, and is not if either alone is not. Otherwise it is halved, at most ten times.
- The distance between two ellipses of a cylinder is taken to the other ellipse itself.
- The nearest places in space are added to the crossings: exactly for two lines, and else the least of a list of places, refined between its neighbours. The lists are 64 even places of a turn and the crossings. With a line or a circle the second list also has the places where the distance in the surface turns, which are exact. With two ellipses there is a third, the places beside 64 even directions of the other, because a steep section bends sharply where it is level. The farthest places between two ellipses come from the same lists.
- On a cylinder two circles or ellipses that are not one are solved only if both go round its axis, as sections do.
- Two ellipses are one if a bound on the distance between them, which can be about twice that distance, is under the tolerance.
- Curves larger or further from the origin than about 1e151 mm give `Geometry(Overflow)`, because products of their distances do not fit in an `f64`.
- The curve followed is chosen from the curves themselves: a line before a circle before an ellipse, then by radii and domain, which a rigid motion leaves as they are, and only then by where the curve lies. The later one is followed. Swapping the arguments gives the same numbers with the two sides swapped.
- `UnsupportedCurve` covers pairs too: splines; two different ellipses on a plane; two ellipses of a cylinder where the one followed stays within the tolerance of the other's plane all the way round; and loops on a cylinder that do not go round it.

## Rejected

- Working out the surface from the two curves: two lines lie in many cylinders, and the booleans know the faces. The author's own.
- Curves in space with no surface: the task is curves on a shared surface, and that search is another one. The author's own.
- Only sampling both curves for their nearest places: it cannot promise to find a shallow crossing, and does not say whether the curves cross. The author's own.
- An overlap given as points at its two ends: P5-38 needs the stretch. The author's own.
- A second error for a pair that is not solved: a variant for a curve that is not solved is already there. The author's own.
- Following whichever curve is given first and mirroring the answer: the two orders then round differently and can disagree at the tolerance. The author's own.
- Choosing the followed curve by where the curves lie before their radii and domain: a motion then changed which was followed, and with it whether two places at a gap were one point. The author's own.
- Merging a cut beside an end of the followed curve into that end: the stretch was then judged at a place the tolerance or more from the other, and lost. The author's own.
- Measuring how far a place is from the end of a stretch on the followed curve alone: a touch just past a seam was then a point or not by rounding. The author's own.
- Taking the contact from the followed curve alone: it changed when both curves were moved. The author's own.
- Solving crossings with no allowance: rounding then decided whether curves that touch exactly were said to cross. The author's own.
- An allowance in units in the last place of the curves' size and place: it changes when the curves are moved, and so did the contact. The author's own.
- The nearest place of two lines as their crossing: for lines off the plane it gave a crossing to lines that never cross, and a touch to lines that do, depending on how the pair was turned. The author's own.
- Judging the distance by the crossings in the surface alone: curves each within the tolerance of the surface were then reported as running together where they were further apart than it, and missed where they came near. The author's own.
- Taking the crossing of two sections where one passes through the plane of the other: for a curve off the cylinder that place is further from the other curve the steeper that is. Past the tolerance it was dropped, and a plain crossing was called a touch. The author's own.
- Comparing heights for two circles that keep to one plane: the heights are then rounding. The author's own.
- The bound from the cylinder and the plane, without halving, as the distance from a circle: it gave two points where the curves never parted. The author's own.
- Refining the greatest distance from samples of a turn: a bulge between two crossings closer than the samples was missed, which gave a false stretch and lost points, depending on the seam. The author's own.
- The distance from a line by its square, as from a cylinder of no radius: for a large circle barely past the line the turns were lost in rounding. The author's own.
- The distance from the other ellipse's plane as the distance from the ellipse: it is many times under where a section is level, which joined two crossings into one point, depending on the seam. The author's own.
- Judging the parts between ends in one pass: a part off the tolerance on one side of a seam then left a false stretch on the other. The author's own.
- The seam of a closed curve as an end that bounds a stretch: the stretches then depended on where the seam was. The author's own.
- Solving loops on a cylinder with the searches for sections: they lose crossings and give wrong contacts. The author's own.
- Halving a part with no limit until the bounds settle it: a distance near the tolerance over a long way takes too many pieces. The author's own.
- Solving two different ellipses on a plane in this part: the search that part 2 needs for splines can serve them too. The author's own.

## Consequences

- A pair of edges is answered only on a surface that both share. The search for edges that pass each other, in the open part 2 of P5-22, can use this for such pairs and keeps its own search for the rest.
- Near a shallow crossing one point stands for a long part of the curves, unless ends of the curves bound it on both sides.
- A short edge that crosses another without getting the tolerance from its line touches it.
- The contact of a very shallow meeting can be up to rounding: a curve that ends exactly on a crossing at under about 1e-6 radians, and rarer cases at larger angles (docs/enhancements.md).
- Places are joined into one point along the followed curve. Two curves alike in kind, radii and domain are told apart by where they lie, which a motion can change.
- At exactly the tolerance the last bit decides, so a pair and the same pair moved can answer differently.
- How far a curve gets from a line or a circle does not rest on samples. Where two sections of a cylinder are nearest and farthest does, as does whether a curve is all within the tolerance of the other (docs/enhancements.md).
- A section that bends more tightly than the tolerance can give two points for one part, and an arc whose own ends are one to three tolerances apart can have places at both joined (docs/enhancements.md).
- `intersect_curve_surface` keeps its own rule for a touch, which rounding can turn into a crossing (docs/enhancements.md).
- The function and type names and the surface argument are public: changing them breaks callers. The result types are `#[non_exhaustive]`, so fields can be added.
- Revisit: if a caller needs shallower crossings than a 1,024th of the tolerance; change `PAST` in crates/intersect/src/curve_curve/carrier.rs. Cheap to reverse: it is private.
- Revisit: when P5-38 needs which way an overlap faces or how far apart its curves are at most; add fields to `CurveOverlap` in crates/intersect/src/curve_curve.rs.
- Revisit: when part 2 adds a search in space for two curves; use it for the refused pairs as well, and for two sections of a cylinder, in crates/intersect/src/curve_curve/carrier.rs. Cheap to reverse: it is private.

## Sources

- docs/plan.md, P5-36, P5-37 and P5-38.
- docs/design.md, "Tolerance model".
- ADR 0322, 0324 and 0353; crates/intersect/src/curve_surface.rs.
- crates/numeric/src/tolerance.rs, `DYNAMIC_RANGE`.

Edit (2026-12-29): PR #487 solves pairs with a spline that meet away from the ends of both curves and the seams of closed ones, by a search of its own in crates/intersect/src/curve_curve/parts.rs. Pairs without a spline keep their solution.
`UnsupportedCurve` still covers a pair with a spline that meets at an end or a seam or that may run together, and the other pairs named above. A pair with a spline is `Transversal` if the curves cross an odd number of times where they stay less than the tolerance apart. That is counted from exact signs, but how near two curves off the surface by different amounts get along it rests on samples, so the contact of a curve that weaves between those inside the tolerance can be wrong (docs/enhancements.md).

Edit (2026-12-29): PR #488 solves pairs with a spline that meet at an end or at a seam, and finds the stretches along which they run together between ends.
`UnsupportedCurve` still covers a pair with a spline that may run together up to a knot. The contact of a curve that ends on the other without a clear way through rests on samples as well: on which side of the other it was last is looked for among 64 places, so that of a curve that weaves between those inside the tolerance can be wrong (docs/enhancements.md).

Edit (2026-12-29): PR #489 lets a knot of a spline, the seam of a closed one, or a place where it goes straight back bound a stretch too, if the curves are the same beside it to rounding. So `UnsupportedCurve` no longer covers splines. The other pairs named above are still refused.

Edit (2026-12-29): PR #PRNUM sends the pairs that had no closed form to the search of PR #487: two ellipses on a plane, two ellipses of a cylinder where the one followed stays within the tolerance of the other's plane, and loops on a cylinder. So `UnsupportedCurve` now covers only curves of other kinds. Pairs that had an answer keep their solution. Two ellipses that are not taken for one now have a stretch all round if they stay within the tolerance all round.
