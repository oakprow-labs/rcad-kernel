# 498. Walls are measured on their surface where their rims cross

Status: accepted, 2026-12-30.

## Context

`overlapping` in `crates/kernel/src/edge_contacts.rs` takes each rim as straight pieces, 32 along a curve. A crossing of two pieces gave a point on a chord, which is inside a cylinder by the sagitta. For walls of radius 4 that was more than the tolerance of 2^-10 mm, so two walls of one cylinder could read as apart, in one order or both.

## Decision

The crossing point is moved square onto the first face's whole surface, and measured from there to the second face's surface. The places along the rims that are looked at, and the crossing of the chords, stay as they are.

## Rejected

- More pieces along a curve: the error gets smaller and stays, and grows with the radius (the author's own).
- Solve where the two curves themselves cross: more code for a point that is only used to measure the gap between the surfaces (the author's own).

## Consequences

- Walls of one cylinder measure as on one another wherever their chords cross.
- The crossing is still found between chords seen along one normal, so it is near the true crossing and not at it.

Revisit: two surfaces whose gap changes quickly near a crossing; solve for the point on the curves in `crossing`. Cheap, the module is private.

## Sources

- `crates/kernel/src/edge_contacts.rs` (`overlapping`, `onto`, `crossing`).
- ADR 0496.
