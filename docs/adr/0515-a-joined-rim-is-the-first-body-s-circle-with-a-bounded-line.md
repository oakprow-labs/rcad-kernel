# 515. A joined rim is the first body's circle, with a bounded line on the other's wall

Status: accepted, 2026-12-31.

## Context

Two bodies stacked end to end have rims that run along one another. The pair becomes one edge, as two straight edges do (ADR 0501). The first body's curve is kept, and the second body's faces need p-curves along it. A whole rim ends where it starts, and two arcs of one rim can have the same ends. A circle's parameter may start anywhere up to `ParameterRange::MAX_ANGLE` from zero.

## Decision

- The piece of each rim is the one that holds the middle of the contact. The second runs the other way if the two tangents there point apart.
- On a flat face the second body gets the circle of the first's curve. If that leaves the face's domain, it gets its own circle, run by the first's parameter. The gap of that one is a bound: the largest height over the plane, added to how far the two circles are apart and how far the first's curve, seen in the plane, is from its circle.
- On a wall it gets a straight p-curve between the places of its old ends.
- The gap on a wall is a bound, up to rounding: the largest height difference, taken at the ends and where the rim is as steep as the line, combined with a bound on the distance across the axis (the offset of the centre, the longest half axis of what is left of the circle, and what the line's angles are off by). It is stored if it is the linear tolerance or more.
- The places where a height or a coordinate turns are counted from the ends of the curve's domain, so the bound and the cap check hold for every legal parameter range. The same is done for the older p-curve of a circle or ellipse on a plane.
- The boolean still refuses these contacts. Joining them follows in its own change.

## Rejected

- Telling the direction from the ends, as for straight edges: a whole rim has one end (the author's own).
- Measuring the wall's gap at the ends and height turns only: on a quarter of a tilted rim whose height runs from 0 to A it finds nothing, and the gap is 0.21 A (the author's own).
- Sampling the gap: it can miss the largest value (the author's own).
- Solving for the exact largest distance in space: a higher-degree equation, for a gain that is under the tolerance in the cases that are answered (the author's own).
- A fixed number of turns on each side of zero: it misses the turns of a domain that starts far from zero (the author's own).

## Consequences

- The bound can be larger than the true gap, so an edge near the tolerance can store a tolerance that it does not quite need. On a very short arc of a wall it can be more than a hundred times the gap.
- The older measure of a circle or ellipse that is followed on a plane is not exact: for a tilted curve whose centre is off the plane it can be under by a second-order part. It is listed in docs/enhancements.md.
- A boolean that answers today can store a larger, true tolerance, or be refused, for an arc on a plane whose parameter starts far from zero.
- `rim_on_cap` does not check that the cap's own circle stays inside the domain. The change that lets booleans reach it must do so first.
- Revisit: if rims within the tolerance are refused or store tolerances for no reason; `pcurve_on_wall` and `rim_on_cap` in `crates/kernel/src/arc_edges.rs`. Cheap to change, as they are private.

## Sources

- crates/kernel/src/arc_edges.rs (`edge_on_edge`, `pcurve_on_wall`, `rim_on_cap`, `turns_within`)
- crates/geometry/src/parameter_range.rs (`ParameterRange::MAX_ANGLE`)
- docs/adr for PR 501, on two edges along one line that the bodies cross along

Edit (2027-01-01): PR #PRNUM joins these contacts in the boolean, and `rim_on_cap` now returns `OffPatch` where the cap's own circle leaves the domain.
