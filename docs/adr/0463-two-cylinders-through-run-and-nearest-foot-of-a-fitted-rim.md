# 463. Test two cylinders through run, and take any nearest foot of a fitted rim from its middle

Status: accepted, 2026-12-27.

## Context

P5-34 asks for parallel, crossing and partly piercing cylinders through `run`. Two cases gave typed errors. An arc of a closed fitted curve that runs past the curve's start was `UnsupportedCurve`, as only circles and ellipses were run on. A point in the middle of a fitted rim has many feet within the tolerance of one distance, which `foot_on` reported as `AmbiguousNearest`.

## Decision

- A closed spline is run on past its end by restricting it on both sides and joining the parts. Ends strictly closer than the tolerance are joined, and the gap counts towards the edge's stored tolerance. At the tolerance or more the arc is refused.
- `foot_on` asks a spline again with a linear tolerance of almost nothing where the first answer is a tie, so the nearest foot by its exact distance is taken. Circles and ellipses already gave a foot there. The tests `a_tie_of_a_spline_is_broken_by_the_exact_distance` and `halving_a_tied_spline_keeps_the_nearer_half` in `crates/kernel/src/locate.rs` hold this.
- Volumes and areas of crossing cylinders are integrals in one variable, with the midpoint rule after a cosine substitution. The error is what doubling the points changes, plus rounding. It is an estimate and not a proof.
- A fitted volume is held to the tolerance times the area of the two walls inside each other, and an area to the tolerance times the length of the curves. Both are absolute.
- At 1000 mm each operation on fitted curves is a test of its own, about 7 s in a debug build.
- At a gap of exactly the tolerance, a parallel pair may give any typed error. A body must have the right volume.

## Rejected

- Taking the exact foot only where a point well inside a face is looked for (the author's own, built first): point-in-solid questions at the middle of a rim still failed.
- Changing `NurbsCurve::nearest_point` (the author's own): its error on a tie is public behaviour of `nurbs`.
- Bounds relative to the size of the operands (the review of P5-33): they can be larger than what they check.
- All six operations of a large scene in one test (the author's own): about 40 s in a debug build.
- Giving a touch of crossing walls a `BooleanFault` now (the author's own): the error of the intersection does not say which kind of touch it is. P5-41 takes it.

## Consequences

- Equal radii that cross stay `SingularIntersection` until P5-42, and touching walls are refused until P5-41.
- Revisit: if a caller needs a tie at the middle of a spline circle to be an error; change `foot_on` in `crates/kernel/src/locate.rs`. Cheap and internal.

## Sources

- docs/plan.md, P5-34, P5-37 to P5-39, P5-41 and P5-42.
- docs/adr/0459-box-and-cylinder-tested-through-run.md.
- docs/adr/0441-meet-two-cylinders-in-one-closed-curve.md.
