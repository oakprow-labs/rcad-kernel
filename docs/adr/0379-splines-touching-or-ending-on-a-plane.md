# 379. A spline's end on a plane is judged by how it leaves, allowing for rounding

Status: accepted, 2026-12-24.

## Context

P5-17, part 2, after [0376](0376-spline-plane-crossings-are-found-by-sign-changes.md): a spline that touches a plane, ends inside the tolerance band or lies in the plane is solved in `crates/intersect/src/curve_surface/spline.rs`. Lines, circles and ellipses are solved already (P5-16), and the answers should agree. Unlike an arc, an open spline has nothing past its ends to look at, and a closed one can have its two ends up to the tolerance apart.

## Decision

- **The end rule.** An end of an open spline inside the band is `Transversal` if the curve is on the plane there, or past it, seen from the side on which its stretch leaves the band, and moves away towards that side. The way it moves is read from the first control point off the height of the end: the first, third, fifth... means it leaves like an odd power. Otherwise the end is `Tangent`.
- **Rounding at an open end.** Whether the end is on the plane, and whether the curve is level there, allow for two input roundings on top of the solver's own. One is 16 steps of an `f64` at the distance of the furthest control point from the world's origin, as in the join of closed ends below. The other is that of the end's parameter: one step times the slope for the height, and 16 steps for whether the curve is level, as P5-16 allows.
- **A short or flat first piece.** The first piece decides only if its largest move is more than `2^degree` times the rounding. If not, the next piece is asked, extended back to the end. Once the pieces so far reach the tolerance or more from the end, the next one must also pass through the end, to within rounding. If it does not, the curve runs level and turns off, and the end is `Tangent`. It is `Tangent` too if no piece can tell.
- **A closed spline with one end in the band.** The stretch ends at the seam, and its side there is the side the other end is on.
- **Ends that differ by rounding are one point.** One end's control point is moved onto the other's, the one nearer to the plane, if their heights differ by no more (`<=`) than the `f64` epsilon times the sum of two terms: 16 times the distance of the furthest control point from the world's origin, and the parameter times the slope at the steeper end. The second term is there because the end of a whole turn is a rounded sum of the start and the turn. Without the join, a circle written as a spline with its seam exactly at the tolerance gave three points where P5-16 gives two.
- **A root at either end of a closed curve is the seam.** `finish` carried a touch at the last parameter a turn back to the start, and rounding could put it beside the start, outside the band, so the seam came back as two points. It now takes both end parameters for the seam's point, for every closed curve.
- **`finish` takes the curve's period**, not whether it is closed, since a spline's turn is the length of its domain. An end's stretch always has its own point, as in P5-16, so an end off the patch does not lose the crossing beside it.
- **A touch** is the least height over its stretch, by branch and bound on the control points and then bisection on the slope. The polished point is kept only if it is as low to within rounding and less than the tolerance from the plane; a knot is kept as it is.

## Rejected

All are the author's own.

- Counting the sign changes only. It calls a curve that starts past the plane, dips further and comes back a crossing, where P5-16 has one touch.
- Reading the first two control points only. It calls heights 0.3T, 0.3T, 0.3T, -1 a touch, though the stretch holds one root.
- Extending the end piece past its end to see the rest of the stretch. It invents a curve that is not there.
- Measuring the rounding at an open end from the plane's origin only, the first version. An independent review showed that it calls an arc that starts level with the plane a crossing: 8,713 of 72,000 such arcs in a check, 0 now.
- Widening every bound of the solver by the distance from the world's origin. Halving and touches are computed from the plane's origin and do not need it.
- Giving a flat first piece longer than the tolerance the last word, the first version. The contact then depended on the knots: an end that leaves like `t^3` with a knot near it came back `Tangent`.
- Asking the next piece from its own start. A curve that is tangent at the end already has a slope there and would be called a crossing.
- The rule for open ends at the seam of a closed spline, the first version. An independent review showed it to call a crossing a touch.
- Taking the two ends of a closed spline for one point however far apart they are. It hides an end that is past the tolerance, so a curve could be said to lie in a plane it leaves.
- Giving the two ends one height and leaving the curve as it was. The pieces beside the seam then disagree with the height at the end, and the search for the lowest point ran out of steps.
- Finding a touch by height alone. It places the point only to the square root of the rounding.

## Consequences

- **An end can differ from P5-16** in these cases:
  - The curve turns back more than once inside the band beside the end, because P5-16 knows the rest of the circle or ellipse.
  - A line or an arc crosses the plane exactly at its end. Rounding then makes P5-16 `Tangent` in about 35 to 50% of random cases far from the origin, and the spline is steadily `Transversal`.
  - An arc starts within the allowance of its extreme point but not at it. For an arc of radius 1 mm, 10 m from the origin, that is up to about 1e-5 mm from the point on a plane through it, and up to about 5e-11 mm for an arc that starts past the plane.
  - The curve turns back exactly at the tolerance, where rounding decides in both solvers.
  - A circle or an ellipse is short of a turn by less than the tolerance, and the plane passes through the gap. P5-16 gives `Tangent` at the seam and the spline `Transversal`. P5-16's side is in docs/enhancements.md, "A crossing in the gap of an arc just short of a turn makes the seam a touch".
- **A level end with a knot very close to it can be `Transversal`.** The curve before the knot is then lost in rounding, and the next piece decides. If the curvature changes at the knot, that piece has a slope at the end. An example is degree 2, knots 0, 0, 0, 1e-8, 1, 1, 1 and heights 0, 0, 2e-8, 1. To within rounding this is a shallow crossing. It goes the other way too: an end that slopes only up to such a knot can be `Tangent`. See "A spline that is level at its end can count as a crossing if a knot is very close to the end" in docs/enhancements.md.
- **A touch of a very small curve over a short domain far from 0 can give `BudgetExceeded`**, because the parameter's rounding is more than the search for the lowest point allows for. It is the second case of "A steep spline at large knots gives `BudgetExceeded` with legal input" in docs/enhancements.md.
- With the seam of a whole circle in the band or at its edge, 400,000 random cases gave no difference.
- docs/enhancements.md has an entry for each limit, with the options.

Revisit: if P5-22 needs an end judged with what follows it on the next edge, or from the faces around it; change `heads_for` in `spline.rs`. It changes the contact callers see but no type, so it is cheap until a caller relies on it.

Revisit: if closed edges whose ends meet only roughly turn up beside a plane at about the tolerance; change the comparison in `join_ends` in `spline.rs` ("A closed spline whose ends are on either side of the tolerance can give a touch beside a crossing" in docs/enhancements.md). The cost is the same.

## Sources

- The rules for touches, stretches and ends: [0322](0322-curve-surface-intersection-is-one-function.md) and [0353](0353-conic-cylinder-near-contact-counts-once.md).
- The task: [docs/plan.md](../plan.md), P5-17.
- Sign changes and the hull: B. Mourrain, F. Rouillier and M.-F. Roy, "The Bernstein basis and real root isolation", MSRI Publications 52, 2005, as cited in [bernstein.rs](../../crates/intersect/src/curve_surface/bernstein.rs).
- How a circle's ends are written as a spline: [analytic.rs](../../crates/nurbs/src/analytic.rs) and [angle_map.rs](../../crates/nurbs/src/angle_map.rs).
- Tests: [curve_spline_band.rs](../../crates/intersect/tests/curve_spline_band.rs) and [curve_spline_oracle.rs](../../crates/intersect/tests/curve_spline_oracle.rs).
- No other kernel's code was read.

Edit (2026-12-24): PR #PRNUM (P5-17, part 3) changes two decisions above, for planes too. A first piece no longer has to move by `2^degree` times the rounding. The first of its control points that moves by more than its rounding says where the curve heads: at once if it is the very first one, and if it is a later one only when no lower power can be lost in the rounding. To say that the curve does not go through, the move that rules a lower power out has to be 8 times as large. A piece that cannot tell leaves it to the next, as before. And ends that differ by rounding are no longer joined by moving one end's control point onto the other's. It is moved straight up or down to the other end's height, and that height is kept for both. See `heads_for` and `join_ends` in [spline.rs](../../crates/intersect/src/curve_surface/spline.rs), and "A spline that hardly moves on its first piece can get a touch at an end where it crosses" in docs/enhancements.md.
