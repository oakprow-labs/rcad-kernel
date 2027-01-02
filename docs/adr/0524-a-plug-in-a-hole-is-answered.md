# 524. A plug in a hole is answered

Status: accepted, 2027-01-02.

## Context

ADR 0518 says when two walls are one, ADR 0520 finds rims inside walls and ADR 0523 draws them, but every pair of walls on one another was still refused. Walls with one solid on each side need nothing more: the choice of faces (ADR 0505), assembly and history take them as they take flat faces.

## Decision

- Walls on one another are taken where they are one cylinder and face opposite ways. A union and an intersection drop both copies, a subtraction keeps the target's.
- Both conditions are asked. The label "on one another" compares only the angles that both walls have, so it is not enough.
- A pair of bodies with any two walls on one another that face the same way is refused whole, as before, as `EdgeOnFace`.
- A rim on a rim whose walls leave it the same way is let through only where those two walls are on one another.
- A plug or pin beside a line where the bodies touch is answered too, where ADR 0522 gave `TangentContact`.
- The second body's seam is not drawn inside the first body's wall (ADR 0523). This is provisional until the owner approves it.

## Rejected

- Answering the opposite-facing walls of a pair that also has walls facing one way: half a pair answered would need every later step to tell the two apart (the author's own).
- Taking every wall pair labelled as on one another: short arcs can be near one another and not be one cylinder (ADR 0518).
- Refusing a rim on a rim whose walls leave it the same way, as before: that is a plug flush with the faces of its hole (the author's own).

## Consequences

- A tool that is subtracted leaves no faces but can leave vertices on the target's edges, where its rims and seam meet them.
- A union that seals a hollow is `VoidResult`.
- Pairs refused before as `EdgeOnFace` can now be refused as `VoidResult`, `NonManifoldResult`, `TangentContact`, `GuardBandViolation`, `ToleranceExceeded` or `Unsolved`.
- Short shared heights with a leaning body are often refused, and so is an exact pair with a seam close beside a straight edge of a part-turn wall (`GuardBandViolation`). The limits are in docs/enhancements.md.
- A flush plug leaves its rims as circles on the flat faces, and a later wall through one is `EdgeOnFace`.
- At exactly the tolerance the last bit decides what is told.
- Revisit: when walls that face the same way are answered, drop the facing test in `lifted`, in `crates/kernel/src/edge_contacts.rs`. Cheap to change. Drawing the second body's seam would change face and edge IDs of results that callers may have saved.

## Sources

- docs/plan.md, P5-39.
- ADR 0505, ADR 0518, ADR 0520, ADR 0523.
- `crates/kernel/src/edge_contacts.rs` (`lifted`, `walls_leave_together`), `crates/kernel/src/assemble/tests/plugs.rs`.

Edit (2027-01-02): PR #PRNUM takes walls that face the same way as well, so a pair is no longer refused whole for having such walls.
