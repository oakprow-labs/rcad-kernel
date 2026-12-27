# 468. Test random pairs and chains with pinned outcomes, and take the ends of a very short curve

Status: accepted, 2026-12-27.

## Context

P5-35 asks for seeded random pairs, chains of ten booleans and identities between two ways of making one solid. It does not say how refusals are told, how a chain goes on after one, or how close measures must be. A chain result showed that `NurbsCurve::nearest_point` gave `Overflow` for an open curve whose ends are within the tolerance and whose distance to the point only rises or only falls.

## Decision

- Outcomes are counted by kind (a body, a `BooleanFault`, or the step and kind of a `Failure`) and the counts are pinned.
- A chain goes on from the body that a refusal hands back.
- Measures are held to absolute bounds of the scene's unit: rounding where every curve is exact, and otherwise the tolerance times a fixed area or length.
- History is checked with `Report::check` everywhere, and also against the shapes of the operands for random pairs.
- Seeds whose outcome rests on the last bit of a sine, or that meet the measures' p-curve gap, are not in the committed set.
- Where `nearest_point` finds no candidate, the two ends are the candidates.

## Rejected

All are the author's own.

- Accepting any typed refusal without counting it: a change in what is refused would pass unseen.
- Ending a chain at its first refusal: most chains would be short.
- Bounds relative to the size of the operands: they can be larger than what they check.
- Comparing shapes exactly for chain results: restricted fitted curves differ in the last bits.
- Treating a short curve as open: it changes the rule for the seam of a closed curve for every caller.

## Consequences

- A change to what is refused changes a pinned count, which needs a line in docs/test-changes.md.
- At 0.125 mm most random calls are refused by the guard band.
- Limits: docs/enhancements.md, "Random pairs and chains: what `run` refuses, and a near miss that measures wrong".

Revisit: when P5-37 or P5-41 give bodies for touching operands, change the pinned counts in `crates/kernel/src/assemble/tests/random.rs` and `chains.rs`. Cheap.

## Sources

- docs/plan.md, P5-35.
- docs/adr/0459-box-and-cylinder-tested-through-run.md, docs/adr/0463-two-cylinders-through-run-and-nearest-foot-of-a-fitted-rim.md.
- crates/nurbs/src/nearest_point.rs.
- No other kernel was consulted.