# 528. A seam or an edge in the band of a touch stands for its line

Status: accepted, 2027-01-02.

## Context

ADR 0522 answers touches whose line is inside both faces and refuses a seam or an edge in the band. There the directions of the two faces differ by up to the band over the radius and read as a crossing.

## Decision

- A straight edge that runs along the line with both ends within the band, and is on the other face at some sampled point, stands for the line.
- On a contact along a straight edge, two directions that leave the same way, of faces that touch with the contact within the band, are labelled by the bend. Faces that are on one another keep that label.
- Where the bend is used and the two still cross there, with no faces on one another, the call is `TangentContact`. This is a round end centred on a box edge, a drum whose axis is up to one band past a side, and any ridge within the band.
- The two faces of such a contact have no arc.
- A straight edge that crosses the line has no vertex on the line there: it is cut where it crosses the seam or edge.
- Another edge of either face that comes into the band away from a vertex on it is refused.
- A call that fails also looks for these contacts, and is told as the touch.
- The lines only add answers. A call that is then `TangentContact` is run again without them, and a body, `NonManifoldResult` or `VoidResult` from that run is the answer.

## Rejected

- Directions with a wider angular margin: the error grows with the band over the radius, and no fixed margin covers it (the author's own).
- Leaving out of `new_arcs` only what is near the line: the line is far from the seam in tolerances (ADR 0521).
- A vertex for both the seam and the line on a crossing edge: they fall within the guard band of each other (the author's own, measured).
- Labelling by the bend where the two cross there: the round end of a drum on a box is a later part of P5-41 (the author's own).
- Dropping the refusal of two that cross: bodies were given where a subtraction is not manifold (the author's own, measured in review).
- Narrowing each new rule until no call is lost: at least three separate causes refused calls that were answered before, and no one condition was found that parts them (the author's own).
- Using the bend on curved edges: rims that touch a straight edge changed their answers, which is a later part (the author's own, measured before the second run existed).
- A field on the contact for the faces: they are found again from the contact, which leaves its users unchanged (the author's own).

## Consequences

- Vertices are on the seam or edge, up to the width of the band from the exact line. No tolerance is stored for the line.
- An edge within a sixteenth past the band still counts as in it.
- Two seams near one line that are apart but within the guard band are refused.
- A touch at one point, and a curved edge in the band, are refused as before.
- A call that fails looks for the contacts again, and one refused as a touch runs all the steps a second time.
- The checks of the lean, of both ends, of a straight edge, of two directions that leave the same way and of the geometry of the second run are only defensive: no case is known where an answer needs one.
- Revisit: when a crossing beside a touch is answered (a later part of P5-41), the refusal of two that cross goes; it is in `judged`. When the lines answer all that is answered without them, the second run goes; it is `as_without_lines` in `boolean/run.rs`. Both are cheap to reverse: no public name or format is involved.

## Sources

- `crates/kernel/src/touch/seams.rs`, `touch/contacts.rs`
- `crates/kernel/src/edge_contacts.rs` (`judged`), `new_arcs.rs`, `new_vertices.rs`, `boolean/run.rs`
- `crates/kernel/src/assemble/tests/touches_on_a_seam.rs`
- docs/adr/0502-*.md, docs/adr/0521-*.md, docs/adr/0522-*.md
- docs/plan.md, P5-41

Paragraph to append to docs/adr/0522-touches-inside-both-faces-are-answered.md:

Edit (2027-01-02): PR #528 answers a straight seam or edge in the band, so the refusal of a seam or a corner there no longer holds for those. The check of the other edges in the band stays. In `boolean/run.rs` a call refused as a touch is now also run without the seams and edges that stand for lines.
