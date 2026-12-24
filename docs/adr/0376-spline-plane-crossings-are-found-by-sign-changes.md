# 376. Spline-plane crossings are found by sign changes

Status: accepted, 2026-12-23.

## Context

P5-17 asks for the points where a spline edge meets a plane or a cylinder, with roots isolated by the convex hull of each Bezier piece and a step budget that gives `BudgetExceeded`. This is part 1: the crossings of a spline with a plane, in `crates/intersect/src/curve_surface/spline.rs` and `bernstein.rs`. A point counts as on the plane if it is less than the linear tolerance T from it, as for lines and conics.

## Decision

- **Sign changes at three levels.** Each Bezier piece is halved until the Bernstein coefficients of its height, less each of `+T`, `0` and `-T`, change sign at most once. No change is plan.md's convex hull test; one change is exactly one root. For a rational curve the height is held times the weight and each level is multiplied by the weight, so the band means the same as for any other curve. The signs at the ends come from the measured height, so a height of exactly T is outside the band.
- **An error where a parameter cannot resolve the curve.** If neither of the two neighbouring `f64` parameters around a crossing is within the tolerance, or a fold lies between two neighbours, the result is `BudgetExceeded`. A 1 m line over a domain 2^-10 long, at knots near 2^20, reaches this with legal input. See "A steep spline at large knots gives `BudgetExceeded` with legal input" in docs/enhancements.md.
- **Rounding only stops the halving.** A part that stays within the rounding bound of a level is not halved further. The tolerance itself does not move.
- **`BudgetExceeded {}`** has the shape of `BooleanFault::BudgetExceeded {}`, and its docs name both causes. plan.md gives the name. The shape is public API and provisional until the owner confirms it.
- **`UnsupportedCurve` for what is not solved yet**: a touch, an end inside the band, a curve in the plane, and any spline with a cylinder. Parts 2 and 3 replace it. Each such case has its own test, named after its input only.

## Rejected

Except for Bezier clipping, these alternatives are the author's own; no source gives them.

- Finding the stationary points first, from the sign of the slope at the ends of each piece. A cubic with a knot at 1/2 three times and heights 1, 1, -3T, -3T, -3T, 1, 1 is flat at both ends of each piece, and a prototype of that method returned `Empty` for its two crossings.
- Bezier clipping, the method of T. W. Sederberg and T. Nishita, ["Curve intersection using Bezier clipping"](https://doi.org/10.1016/0010-4485%2890%2990039-F), Computer-Aided Design 22(9), 1990, pages 538-549. It is fast on simple roots, but gives neither a count nor the side the curve is on. That judgement is the author's: the paper is cited for the method and was not read.
- Dropping a crossing that no parameter is near enough to, which `finish` would do without a word.
- Widening or narrowing the tolerance by the rounding bound, which would move the strict comparison.
- A variant for each cause of `BudgetExceeded`. A field can say which later without breaking a caller.
- One PR for all of P5-17, which is over a 30 minute review.

## Consequences

- Until parts 2 and 3 land, whether a spline is supported depends on where it is, not only on its kind.
- A dip to exactly the tolerance can be judged either way, because its lowest point is rounded, or is not a parameter at which the halving measures the height. With weights 1, 4, 1 and a lowest point at -T, `point_at` gives just under T at t = 0.25, and the result is `UnsupportedCurve`; at t = 0.5 it gives just over T, and the result is two crossings. With equal weights and the lowest point at t = 0.3 it gives exactly T, and the result is still `UnsupportedCurve`. See "A spline that dips to exactly the tolerance can be judged either way" in docs/enhancements.md.
- Where several points of one stretch are on the plane to within rounding, which of them is named depends on rounding. The number of points and the contact do not.
- The part of the rounding bound that grows with the number of halvings is argued, not tested: no test fails without it. See "No test needs the part of a spline's rounding bound that grows with the halvings" in docs/enhancements.md.
- Revisit: if callers need to know which cause a `BudgetExceeded` has; add a field to the variant in `crates/intersect/src/error.rs`, which `#[non_exhaustive]` allows. Cheap.
- Revisit: if real models run out of steps; raise `HALVINGS` in `crates/intersect/src/curve_surface/spline.rs`. Cheap.

Sources: B. Mourrain, F. Rouillier and M.-F. Roy, ["The Bernstein basis and real root isolation"](https://library.slmath.org/books/Book52/files/24roy.pdf), MSRI Publications 52, 2005 (propositions 2.4, the count and its parity, and 2.8, the hull; corollary 2.11, halving; read for the statements only, nothing copied); docs/plan.md, P5-17; docs/design.md, "Crate layout"; `BooleanFault::BudgetExceeded` in `crates/kernel/src/boolean.rs`; `finish` in `crates/intersect/src/curve_surface.rs`; tests in `crates/intersect/tests/curve_spline_plane.rs`, among them `a_dip_past_the_band_at_a_knot_is_seen_though_the_pieces_end_flat`, `a_steep_line_at_the_largest_knots_needs_a_tolerance_over_its_steps` and `a_rational_dip_to_exactly_the_tolerance_is_outside_the_band`. No other kernel's code was read.

Edit (2026-12-24): PR #379 (P5-17, part 2) solves the touch, the end inside the band and the curve in the plane, which are `UnsupportedCurve` above. A dip to exactly the tolerance can still be judged either way, now between a touch and two crossings. The rounding bound no longer only stops the halving: it also decides whether an end is on the plane or level there, and it is used in the search for the lowest point.

Edit (2026-12-24): PR #PRNUM (P5-17, part 3) added the unit test `a_cylinder_allows_for_the_rounding_of_the_products_too` in `crates/intersect/src/curve_surface/spline.rs`, which counts the steps of the bound and so fails without the part that grows with the halvings. No test on a curve needs that part, and the entry in docs/enhancements.md is now headed "No test on a curve needs the part of a spline's rounding bound that grows with the halvings".
