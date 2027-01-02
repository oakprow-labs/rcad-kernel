# 526. Near misses of overlapping walls are tested

Status: accepted, 2027-01-02.

## Context

ADR 0524 and ADR 0525 answer walls of one cylinder that overlap. Their behaviour near the tolerance, in chains and over random pairs needed tests.

## Decision

- Under the tolerance, the answer is checked against one cylinder, to within the tolerance times what a larger radius would add.
- At the tolerance and over it, a refusal of any kind is accepted, and a body must have the volume of two separate walls. At exactly the tolerance, a body within the tolerance times the area is accepted. Radii two tolerances apart, with seams not in line, must be answered.
- A leaning drum is pinned as `TangentContact` where its seam runs into the other cylinder by the tolerance or more over its own length, and as joined elsewhere.
- The new ring sector sweeps keep two seams that are off the sectors' sides a quarter of a sector apart within their sectors, or at the same place in them. Nearer seams are a correct `GuardBandViolation`.

## Rejected

- Naming the fault of every refusal at or over the tolerance: the last bits and the seams pick it (the author's own).
- Letting the sweep accept `GuardBandViolation`: it would also pass a wrong refusal of a pair that is clear (the author's own).
- Pinning an internal failure of drums with close axes: it would pin a fault as right (the author's own).

## Consequences

- Parallel drums that overlap with close axes can be `Unsolved` far beyond the tolerance, up to some hundreds of tolerances of offset (docs/enhancements.md). This is older than P5-39. The tests accept it as a refusal.
- Revisit: if the step that finds the new arcs answers these pairs or refuses them by name; tighten the accepted refusals in `crates/kernel/src/assemble/tests/near_walls.rs`. Cheap to change.

## Sources

- docs/plan.md, P5-39.
- ADR 0503, ADR 0518, ADR 0524, ADR 0525.
- `crates/kernel/src/assemble/tests/near_walls.rs`, `crates/kernel/src/assemble/tests/ring_sectors.rs`.
