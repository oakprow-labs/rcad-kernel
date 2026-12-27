# 383. A spline meets a cylinder through its squared distance from the axis

Status: accepted, 2026-12-23.

## Context

P5-17 needs a spline edge with a plane and with a cylinder. This is part 3, and it follows part 2 (PR #379). Parts 1 and 2 solve the plane by halving Bezier pieces until the signs of their Bernstein coefficients show that each level of the tolerance band is crossed at most once. The distance from an axis is a square root, so it has no Bernstein coefficients.

Part 2 also decides whether a spline goes through the surface at its end. It asked for a piece that moves by `2^degree` times its rounding. A cylinder doubles the degree. A straight line written at degree 13 then got a touch at an end where it crosses, even if it went out by 56 tolerances over 1 mm, 1 m up the axis.

## Decision

- **The solver works on the squared distance from the axis.** Along a rational curve of degree p it is `(x^2 + y^2) / w^2`, a quotient of two polynomials of degree 2p. The three levels are `(R + T)^2`, `R^2` and `(R - T)^2`. Heights at points, touches and deviations are still measured as distances, so the tolerance keeps its meaning.
- **One solver, two carriers.** `Carrier` in `carrier.rs` holds what differs between a plane and a cylinder. The scan, the touches, the end rule and the seam are shared.
- **A wall thinner than the tolerance has no inner level.** If `R < T`, no point is `T` inside the wall, so that level is skipped. At `R = T` exactly it is kept, and only the axis reaches it.
- **The rounding of a squared distance is bounded by twice the largest distance of the part's control points from the axis, times the rounding of a coordinate.** It includes `p + 4` more steps for the products. As before it never moves the tolerance.
- **The first control point that moves by more than its rounding says where the curve heads at an end, at any degree.** If it is the very first one, the curve has a slope and that settles it. If it is a later one, the curve is level there, and a lower power may be lost in the rounding. Along `t^k`, control point `i` moves `i` choose `k` times as far as control point `k`. So a lower power is ruled out if some control point moves further than that power could have moved it. This replaces the factor `2^degree` of part 2, for planes too.
- **To say that a level curve does not go through takes 8 times as much as to say that it does.** If it is less, the next piece is asked, which is longer and may show a slope. If no piece tells, the end is a touch, as before.
- **The ends of a closed curve are joined by moving one of them straight up or down, and by storing the shared height.** This replaces the way of part 2 for planes too.
- **The budget stays 64 times the degree of the polynomials times the number of pieces**, so it is twice as large for a cylinder. Measured on 32 fitted edges (16, 50, 64 and 200 cubics, the axis moved by 0 to 100 tolerances): at most 244 of 6144 halvings for 16 cubics, 286 of 19,200 for 50 and 470 of 76,800 for 200.
- **A squared distance that does not fit an `f64` is `Geometry(Overflow)`.** This happens from about 1e154 mm on.

## Rejected

The author's own options, with no outside source, unless one is named.

- **The fixed noise bound `2 (R + T)` of the design for this task.** It is not proved for a curve far larger than the cylinder. The distance of the control points covers that case.
- **The factor `2^degree`, capped at `2^25`**, as this part had it at first. It called an end a touch where a line of high degree crosses. From degree 22 on it also took `t^8` for `t^9`, which made a crossing of an end where the curve would turn back.
- **That factor, unless the very first control point moves.** It mends the lines, but not a curve that is level at its end: `t^3` at degree 25 still got a touch, and so did `t^8` its false crossing.
- **The same margin for yes and for no.** With none, a slope that is lost on a short first piece gives a touch, though the next piece shows it. With 8 for both, cubics in 200 pieces that leave like `t^3` do worse than under part 2's rule.
- **Copying one end of a closed curve onto the other**, as part 2 did. The ends may be nearly the tolerance apart along the wall. The last piece would then leave the wall by a noticeable share of the tolerance, and `LiesIn` would report a deviation that the curve does not have.
- **Storing the shared height without moving the point.** The pieces beside the seam then disagree with their own end. The search for a touch halves without end between the two and gives `BudgetExceeded`.
- **Squaring `R - T` when it is negative.** It makes a level that no point reaches, and the halving does not end near it.
- **Counting the radius in the size that the rounding grows with.** No test could tell the difference: a part that is flat beside the wall is as far from the axis as the wall.
- **Halving the distance itself with bounds from the control points, without signs.** It does not show that a level is crossed at most once.

## Consequences

- `UnsupportedCurve` is no longer returned for a spline.
- A line in one piece that starts just past a wall is a crossing at every degree up to 25, up to 1 km from the origin.
- What the rounding can still hide is in docs/enhancements.md. A line of degree 5 in 200 equal pieces, 1 km out, gets a touch if it goes out by up to about 2.3 tolerances, and at degree 25 by up to 34. A curve that is exactly level at its end is hit sooner: cubics in 200 pieces that leave like `t^3`, up to about 15 tolerances at 100 mm and 153 at 1 m. That is for a curve about 1 mm long. The limit grows with the furthest point of the curve: about 31 for one from 100 to 200 mm up the axis.
- A point no further than the tolerance from the axis gives `AmbiguousNearest`, as for a line: it has no parameter on the cylinder.
- A fitted edge whose error is near the tolerance gives many touches, and a stretch in the wall is one point without its length. Both are in docs/enhancements.md.
- As a dev-dependency, `fit` gives the tests real fitted edges.
- Revisit: the budget, if a valid edge gives `BudgetExceeded`; `HALVINGS` in `crates/intersect/src/curve_surface/spline.rs`. Cheap.
- Revisit: the rounding that an end is judged by, if an edge of many pieces gets a touch where it crosses; `Height::rounding` and `Piece::heads_for` in the same file, with a bound that `restrict` in `nurbs` returns. No caller would break.
- Revisit: the squared form, if a cone or a sphere is added. Both have a polynomial of degree 2 in the coordinates too, so they would be new kinds of `Carrier`. No caller would break.

Sources: B. Mourrain, F. Rouillier and M.-F. Roy, "The Bernstein basis and real root isolation", MSRI Publications 52, 2005 (the sign rule, the hull and the halving; the source part 1 cites). The coefficients of a product and those of `t^k` follow from the definition of the basis. The rules for contacts are those of P5-16: [crates/intersect/src/curve_surface.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/intersect/src/curve_surface.rs) and [docs/adr/0322-curve-surface-intersection-is-one-function.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0322-curve-surface-intersection-is-one-function.md). The nearest-point rule at the axis: [crates/geometry/src/nearest_point.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/geometry/src/nearest_point.rs). The task: P5-17 in [docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/plan.md). The halvings are measured by this PR's test `a_fitted_edge_takes_less_than_a_tenth_of_its_budget` in `spline.rs`; the limits at the ends were measured with a throwaway program that is not in the repository. No other CAD kernel was consulted.
