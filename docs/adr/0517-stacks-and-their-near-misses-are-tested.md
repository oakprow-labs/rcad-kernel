# 517. Test stacks and their near misses, and name no fault at exactly the tolerance

Status: accepted, 2027-01-01.

## Context

Drums that stand on one another are joined at their shared rim. Rings, parts of rings, chains of three and pairs that nearly match had no tests of their own.

## Decision

- Expected volumes, areas and counts are worked out by hand.
- Where the last bits decide at exactly the tolerance, a test asks for a typed fault or a right answer and names no fault.
- A union of a near miss under the tolerance is joined again with a box whose side is square to both walls. Exact stacks are also cut at a lean.
- A long tilted drum that is refused as `TangentContact` is written down as a limit and not repaired here.

## Rejected

- Asking for `EdgeOnFace` for axes exactly the tolerance apart: another maths library gave `TangentContact`. The author's own.
- Pinning the `Unsolved` of a leaning cut across a near-miss joint: it is a recorded limit, not behaviour to keep. The author's own.
- Pinning an answered union of drums whose axes are apart: it has slivers on the caps and is a recorded limit. The author's own.
- Letting the step that finds the vertices pass such a seam here: it belongs with the tangent contacts of P5-41. The author's own.

## Consequences

- With seams in line, two drums of one radius on one axis with a gap between their caps of more than the tolerance and less than 100 tolerances are `GuardBandViolation`, and so are drums on one axis that stand on one another and whose radii differ by more than the tolerance and less than 100 tolerances. With the seams 1 radian apart, as tested, such caps give two shells and such radii a step.
- Caps of two drums of one radius on one axis that are sunk into one another by more than the tolerance are `EdgeOnFace`, with seams in line or apart. At exactly the tolerance rounding decides whether two drums are refused, and with which fault, or joined. A smaller drum sunk into a wider one is refused while its rim is near the cap, and joined once it is clear.
- Drums whose axes are a few tolerances apart are refused (`GuardBandViolation` with seams in line, mostly `EdgeOnFace` with seams apart) or, with some seams, answered.
- A long tilted drum is answered or refused by where its seam is.
- Revisit: when P5-41 takes tangent contacts, or the leaning cut across a near-miss joint is answered; widen these tests then. Cheap to change, as only tests and documents are touched.

## Sources

- docs/plan.md, P5-39 and P5-41.
- `crates/kernel/src/assemble/tests/stacked_rings.rs`.
- docs/enhancements.md, "Flush faces: what is left" and "Stacked drums: a long tilted one can be refused".
