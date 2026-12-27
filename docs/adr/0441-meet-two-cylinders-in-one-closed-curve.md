# 441. Two cylinders meet in one closed curve by the cosine of its parameter, and a touch is a typed error

Status: accepted, 2026-12-26.

## Context

Part 1 of P5-15 (ADR 0438) left the pairs where only some rulings of the thinner cylinder meet the wider, and those that touch. In the first the curve turns back at two rulings, where its height has an infinite slope by the angle. Near a touch, a change in the input smaller than the tolerance changes how many curves there are.

## Decision

- With `T` the linear tolerance, `r <= s` the radii and `h` the distance of the axes as lines, let `d` be the larger of `T` and `64 eps` times the reach of the patches over the sine of the angle between the axes. No curve if `h - r - s >= d`; two if `h + r - s <= -d`; one if `h + r - s >= d` and `h - r - s <= -d`; otherwise the pair touches or nearly does.
- `d` is over `T` only for nearly parallel axes, where the direction square to both, and with it `h`, rounds by more than `T`. It holds for part 1's two results too.
- A touch is `IntersectError::SingularIntersection { point }`, with the point halfway between the two surfaces on the line square to both axes. It is judged on the whole cylinders, so the point can be outside the patches. The variant is `#[non_exhaustive]`.
- The one curve is on the ruling at `middle + half cos p` of the thinner for the parameter `p`, with `half` found from `h + r - s` and `r + s - h`, so that it is exact where it is near a half turn.
- The root of the quadratic is taken as `sin p` times a factor that is never 0, by `cos a - cos b = 2 sin((a + b) / 2) sin((b - a) / 2)`. The point and the slope are then smooth where the curve turns back.
- Fitting, the two closeness tests, cutting, p-curves and loosening are part 1's, over `p` in place of the angle.
- An end of a patch is first found as an angle on the thinner, as in part 1. The inverse cosine is flat where the curve turns back, so the last bit of an angle there is about 1e-8 rad of `p`. The place is therefore found again as the change of sign of the distance from that end. Places where the curve only grazes an end are kept as they are.
- Radii under `T` stay `UnsupportedSurface`. Pairs that ADR 0418 solves as ellipses stay so.

## Rejected

- The two halves of the curve as two pieces, joined at the turning points: the slope by the angle is infinite there, and the plan asks for one curve. The author's own.
- `T` alone as the limit for nearly parallel axes: for axes 1e-4 rad apart and patches that end 300 m out, `h` can round by 8.5 `T`, so the count could be wrong without an error. The author's own.
- An answer for a touch, as a point or as curves that cross: P5-42 lifts `SingularIntersection` for cylinders, and until then the plan asks for the error.
- More fields, such as the parameters on both surfaces or how far the two are from a touch: a caller can work out the first from the point, and they can be added later. The author's own.
- Solving pairs whose touch is outside the patches: it needs a bound on how far the undecided part reaches. In docs/enhancements.md. The author's own.
- Keeping the inverse cosine as the place of a cut: with a radius of 100 mm and a rim 3e-7 mm from a turning point, the arc ended at the turning point and not at the rim, and the error grows with the size. The author's own.

## Consequences

- Swapping the two surfaces gives the same points, since the pair is put in one order first.
- Measured on 190 whole pairs at the default tolerance: one curve in each, none refused, and at most 0.5 `T` from the exact curve in all but two. Those have thinner radii of 2.9 and 7.8 m, are almost two curves, and are 1.7 and 3.2 `T` off.
- Wide pairs that are almost two curves are slow: half of 20 took over 21 s, and the slowest 111 s (docs/enhancements.md).
- Nearly parallel pairs between `T` and `d` from a touch, which part 1 solved, are now refused.
- Revisit: if P5-22 meets pairs that touch outside their patches; bound the undecided part and answer from the arcs outside it, in `pieces` of crates/intersect/src/surfaces/cylinder_branches.rs. Cheap, and it only turns errors into answers.
- Revisit: when P5-42 returns curves that cross; the variant then stays for the pairs it does not cover. Removing or renaming it would break callers.

## Sources

- docs/plan.md, P5-15 (the parameter, the boundary and the name of the error) and P5-42; docs/design.md on tangent and singular contacts.
- ADR 0438 (the fit and its closeness) and ADR 0418 (the closed forms and the fixed order of a pair).
