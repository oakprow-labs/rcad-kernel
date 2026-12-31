# 505. Bodies that stand on one another are joined

Status: proposed, 2026-12-30.

## Context

P5-38 takes faces on one plane. The contacts round an overlap already carry labels, and the table of choices already covers faces on one another. Every such pair was still refused as `EdgeOnFace`.

## Decision

- A pair of bodies is taken if every overlap at its contacts is of two planes with one solid on each side. Otherwise it is refused whole, naming the first contact with an overlap, as before.
- A union and an intersection drop both copies of such a region. A subtraction keeps the target's.
- In a subtraction, a contact whose two sides get one choice in each body is turned into a touching contact before the edges of the arcs are made. A tool that stands on the target leaves no mark on its faces.
- The outline of a region stays as edges of a union's result.
- At a contact with faces on one another, any other two directions that are one are `TangentContact`.
- Overlapping cylinder walls are not taken, whichever way they face.

## Rejected

- Lifting same-side overlaps in the same change: the assembly and the history need their own rules (the author's own).
- Taking the stacked overlaps of a mixed pair and refusing only at the others: no part of the result can be given without all of it (the author's own).
- Keeping the outline arcs in a subtraction: it splits the target's faces where nothing is cut, and gives new IDs for nothing (the author's own).
- Merging the pieces of one plane in a union: P5-53 is the separate merge operation (docs/plan.md).
- Labelling an unlisted coincident direction by the order round the edge: the answer then rests on rounding (the author's own).

## Consequences

- Bodies sunk under the tolerance into one another are joined, and their intersection is empty.
- A prism whose end is under one tolerance inside a side of a box is joined to it, where it was refused.
- At a gap of exactly the tolerance, a few calls go from `EdgeOnFace` to `Unsolved` (16 of 54,000 in a review sweep), some without naming an edge or a face.
- ADR 501 says that faces that overlap stay refused; that now holds only for the cases above.
- Revisit: a caller needs one face where two bodies met; P5-53 would merge them, with no change here.
- Revisit: a caller needs a mark where a tool stands; a separate imprint operation would make it, since adding the mark to subtraction would change face IDs that callers may have saved.

## Sources

docs/plan.md P5-38 and P5-53; `crates/kernel/src/edge_contacts.rs` (`lifted`, `part_nothing`, `judged`); `crates/kernel/src/assemble/tests/stacked.rs`; ADR 454, ADR 499, ADR 501.

Edit (2026-12-31): PR #PRNUM takes overlaps with both solids on one side too, so a pair is no longer refused for them, alone or beside overlaps with one solid on each side. Only overlapping cylinder walls are refused at a contact.
