# 513. Faces on one plane are pinned by seeded sweeps

Status: accepted, 2026-12-31.

## Context

P5-38 answers flat faces on one plane. Its last part asks for seeded sweeps, results near the tolerance and the documents. A review found that a short arc of a rim beside a contact was dropped: the foot of its middle is clamped to the end of the contact's edge.

## Decision

- A piece is a rim's only if its middle is also less than half the linear tolerance (`<`) from its foot along the edge. A piece shorter than the tolerance is none, so the middle of a real arc past an end is at least that far.
- Random pairs of bodies of one to four blocks and 45 degree prisms, and chains of 8 booleans, are checked against quarter cells, with pinned outcome counts. Prisms are used only on units of 1 mm or more.
- Random boxes and drums on shared planes are checked at points and by the identities of volume. Chains of them are checked against what each link was made of. The committed chains are every other seed. The odd ones, on the large unit, could take minutes before PR #512; since it, none of seeds 0 to 428 takes a second in a release build.
- A tilted and offset box on or in a cube must give a volume within the tolerance times the shared area of that of the tilted solids, or a typed refusal. The calls that commit 48e2e1a2 answers must still be answered. Level cases strictly under the tolerance off, along the axes of the world, must give a body.
- A tilted case at exactly the tolerance is on the list of 48e2e1a2 only along the axes of the world, as rounding decides the turned ones.
- The turned places of that sweep are one frame, which tilts one normal.
- P5-38 is complete. Flat caps that share a whole rim are left to P5-39: each rim lies in the other body's wall.
- `CoincidentFaces` stays, and its documentation says that no call returns it yet.

## Rejected

- Excluding the ends of the contact (`<` at both): a middle exactly at an end is on the contact, and an existing test pins it (the author's own).
- Holding P5-38 open for caps that share a whole rim: the work is that of round rims and seams, which P5-39 takes (the review of the P5-38 plan).
- A volume bound taken from the untilted bodies: it is not well defined for tilted boxes (the review of the P5-38 plan).
- Removing `CoincidentFaces`: it would break a public enum's callers (the author's own).
- Pinning outcome counts for the tilted sweep: near the tolerance the last bit of a sine can change them (the author's own).

## Consequences

- Calls with such an arc give bodies. In the case tested, pieces under the guard band are `GuardBandViolation` when the notch is cut.
- Overlaps under about 32 tolerances wide can be `Unsolved`; see docs/enhancements.md, "Flush faces: what is left".
- Revisit: a change to the guard band or to the point search for a group moves the pinned counts and the lens case; change them in `flush_random.rs` and `flush_near.rs`. Cheap, as they are tests.

## Sources

- docs/plan.md, P5-38 and P5-39.
- `crates/kernel/src/new_arcs.rs` (`is_rim`).
- `crates/kernel/src/assemble/tests/flush_random.rs`, `flush_near.rs`, `flush.rs`, `stacked.rs`.
- `crates/kernel/src/new_vertices.rs` (`check_lying`), `crates/kernel/src/new_vertices/approach.rs` (`passes`).
