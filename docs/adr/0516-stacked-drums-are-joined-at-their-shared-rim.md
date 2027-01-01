# 516. Stacked drums are joined at their shared rim

Status: proposed, 2027-01-01.

## Context

ADR 0511 found rims that run along rims and refused them after the search. The step that makes one edge of two such rims, with a p-curve on each body's faces, was in place. A face of a flat cap can end so near its rim that the other body's circle leaves its domain, and then the cap's own circle is drawn. The labels of the faces are taken at the middle of an arc and say nothing about how two walls part further along.

## Decision

- A rim on a rim is one edge, reported as `Merged`, as a straight edge of both is (ADR 0501).
- The two whole circles must be one circle, strictly under the tolerance, and walls on one another are still refused whole.
- A rim on a rim where a wall of each body leaves it the same way along the axis is `EdgeOnFace`, as before. Only the sign of the two directions is read.
- Where the cap's own circle leaves the domain as well, `rim_on_cap` returns `OffPatch`, which the boolean reports as it does the other faults of that step.
- The nine tests that asked for a refusal of such a pair keep their names and move to pairs whose walls overlap. Each old pair has a new test. This is provisional until the owner approves the PR.

## Rejected

- Lifting the refusal for every rim on a rim: tilted bodies flush at an end then fail in a later step, as `SingularIntersection` or with no fault named (the author's own).
- Removing or renaming the nine tests (the author's own).
- Drawing the rim in by the last bits where the cap's own circle leaves the domain: no body of this library has so tight a cap (the author's own).
- Leaving the circle as it is and letting validation refuse the result, which names no face (the author's own).

## Consequences

- Drums, rings and wedges that stand on one another are answered, or are `NonManifoldResult` where the result would touch itself.
- A caller-built cap whose domain ends exactly on its circle can be refused over a last-bit rounding.
- Stacked drums with radii or axes slightly apart can leave a later boolean across the joint `Unsolved`, as can a second drum tilted by about 0.98 tolerances at the rim, or off by a mix of offset, radius and tilt.
- A tilted plug on the mouth of an equal bore can be `SingularIntersection` or `UnsupportedPair`, and a ring on a ring with the same bore, tilted within the tolerance at the bore, `Unsolved`, `SingularIntersection` or `UnsupportedPair`. All were `EdgeOnFace`. No body is wrong. Rings that share no rim fail the same way at the same tilts, so the join does not cause it (docs/enhancements.md).
- Revisit: a real model is refused with `OffPatch` here, or walls that leave a rim the same way are solved; `rim_on_cap` in `crates/kernel/src/arc_edges.rs` and `walls_leave_together` in `crates/kernel/src/edge_contacts.rs`, both private and cheap to change.

## Sources

- ADR 0501, ADR 0511, ADR 0515.
- `crates/kernel/src/arc_edges.rs` (`rim_on_cap`, `edge_on_edge`), `crates/kernel/src/edge_contacts.rs` (`touching_contacts`, `walls_leave_together`).
- `crates/kernel/src/assemble/tests/stacked_drums.rs`, `crates/kernel/src/assemble/tests/ring_sectors.rs`.
