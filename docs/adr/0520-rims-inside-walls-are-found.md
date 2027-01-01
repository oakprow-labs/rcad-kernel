# 520. Rims that lie inside walls are found, and still refused

Status: proposed, 2027-01-01.

## Context

Where two cylinders of one radius overlap, or a plug sits in a hole, a circle edge of one body lies inside the wall of the other. The step that finds the vertices refused that before the contact could be seen. Answering such pairs needs the contact and its labels first, without changing what a boolean answers.

## Decision

- A circle may lie in a wall if each stretch that it shares with the face is inside it, or along a circle edge that is one circle with it. Along any other edge it is `EdgeOnFace`. An ellipse inside a wall stays `EdgeOnFace`.
- Such a stretch is a contact: in the face for the one body, on the rim for the other. A stretch whose middle is on a straight edge of the wall, as on its seam with no vertex there, is refused and not skipped.
- Walls on one another are still refused, as `EdgeOnFace`.
- `touching_contacts` also refuses a rim in a wall where no wall beside the rim is on the other's. The two part further on, and the labels are taken at the rim only.

## Rejected

- Taking the labels at the rim as they are where the walls part: in a sweep of about 26,300 calls on 1d7782f7, 24 then gave a body or `NonManifoldResult`. Those looked at were plausible, but nothing in the labels guarantees it. A second sweep of 30,000 calls gave no body without the check; 48 ended as `Unsolved` (the author's own).
- Skipping a stretch whose middle is on a straight edge of the wall: a contact would be lost without a word (the author's own).
- Keeping the refusal in the step that finds the vertices until all of P5-39 is ready: the labels could then not be tested on their own (the author's own).

## Consequences

- In the sweeps, no refusal of a boolean became an answer, and no answer changed but one: where a gap equals an edge's stored tolerance to the last bit, a call that gave a body can now be `EdgeOnFace`. The middle of the rim then counts as on the wall while its ends do not. It was one pair of about 17,000 in the review's sweep. A gap just under the stored tolerance was refused before too.
- Near misses can be refused for another reason, because later steps are reached: about 6% of the sweep went from `EdgeOnFace` to `GuardBandViolation`, `AmbiguousVertices` or, rarely, `TangentContact`. Most calls that still end as `EdgeOnFace` name another edge and face (11,049 of 15,942 in the second sweep). ADR 0511 accepted the same kind of change for rims along rims.
- Four existing tests ask for the refusal one step later (docs/test-changes.md).
- Revisit: when walls that are one are answered; lift the refusal in `edge_contacts` for walls that `walls_are_one` accepts, and keep the one for walls that part. Cheap, as all of this is private.

## Sources

- docs/plan.md, P5-39.
- ADR 0503, ADR 0511.
- `crates/kernel/src/new_vertices.rs` (`check_lying`), `crates/kernel/src/new_vertices/lying.rs` (`shared_stretches`), `crates/kernel/src/edge_contacts.rs` (`stretches`, `wall_parts`, `touching_contacts`).
