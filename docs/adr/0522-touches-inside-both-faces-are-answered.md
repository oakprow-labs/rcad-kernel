# 522. Faces that touch inside both are a contact of two faces, and anything else near the line is refused

Status: proposed, 2027-01-01.

## Context

ADR 0521 finds where two planes or cylinders touch and which face is outside the other. P5-41 answers those touches in parts. This part takes the line that is inside both faces.

## Decision

- A touch is taken up at the step that finds the vertices, where an edge of one body touches a face of the other, exactly one face beside the edge touches that face, the point is inside the face, and neither face has a vertex within the band.
- After the vertices are joined, each stretch of the line that is inside both faces is a contact of the two faces that crosses nothing. `check_contacts` then refuses a result that keeps both.
- `new_arcs` leaves out the whole pair of faces of such a contact, and refuses an arc that ends at a point of the line.
- The call is refused if another vertex is on both faces, a vertex of the line ends no stretch, a piece inside both faces lacks a vertex at an end, a contact along an edge or an arc ends at a vertex of the line, or an edge of either face comes into the band elsewhere than within three band widths of a vertex where it meets the line.
- A wall that leans against the plane or the other wall is refused where the radius times the square of the sine of the lean is a 64th of the tolerance or more (`>=`).
- A call that has taken up a touch ends in a body, `NonManifoldResult`, `VoidResult`, or `TangentContact` of the first touch, which is the fault and the names it had before, the first operand's entity first. Every other fault or failure of any step is told so.

## Rejected

- Leaving out of `new_arcs` only what is near the line: the line can be far from a seam in units of the tolerance (ADR 0521, Consequences).
- Deciding every refusal after the vertices are joined: a flush drum would reach `check_lying` first and change its fault (the author's own, not measured here).
- Letting a later step's own fault or failure through: calls that were `TangentContact` became `Unsolved` or `GuardBandViolation` (the author's own, measured).
- Finding each later failure at its cause: the causes belong to later parts of P5-41, and a case not found would stay an internal fault (the author's own).
- Carrying the touches through every step to the error, in place of finding them again on failure: it changes the signature of each step for a path that only failures take (the author's own).
- Taking `r cos a` for the reach of a leaning rim in `touch`: it changed the band and the 45 degree case that the tests of ADR 0521 pin, and does not cover two walls (the author's own).
- Each rim's own nearest point as the ends of the stretch (ADR 0521).
- Telling edges in the band from their vertices alone: a rim of a hole can come near the line with no vertex there (the author's own).

## Consequences

- Touched rims and edges are cut in two pieces with new IDs. Faces that are only touched are not cut.
- A face of a touching pair with a spline edge is refused, wherever the edge is.
- An overlap under the tolerance is taken as a touch and the surfaces are kept as given.
- A call that fails runs the step that finds the vertices a second time.
- A call with a touch and, elsewhere, a rim inside a wall (ADR 0520) is `TangentContact`, where the rim alone is `EdgeOnFace`.
- A seam in the band where the intersector gives no point on the line is not seen as a touch, and can still be the internal fault `OddVertex`.
- Revisit: when a seam or an edge on the line is answered (the next part of P5-41), the band checks in `touch/contacts.rs` give way to labels by the bend, and the rule in `boolean/run.rs` is narrowed or dropped once no later step fails beside a touch. It is cheap to reverse: no public name or format is involved.

## Sources

- `crates/kernel/src/touch/contacts.rs`, `crates/kernel/src/touch/contacts/tests.rs`, `crates/kernel/src/touch.rs`
- `crates/kernel/src/new_vertices.rs` (`meet`, `first_touch`), `crates/kernel/src/new_arcs.rs`, `crates/kernel/src/boolean/run.rs`, `crates/kernel/src/assemble.rs` (`check_contacts`)
- `crates/kernel/src/assemble/tests/touches_inside.rs`, `tangent_oracle.rs`
- docs/adr/0520-rims-inside-walls-are-found.md
- docs/adr/0521-touch-judged-by-the-gap-along-one-direction.md
- docs/plan.md, P5-41

Edit (2027-01-02): a call with a touch and, elsewhere, a rim inside a wall is no longer always `TangentContact`. Where the rim is that of a plug with one solid on each side of the wall, the call now gives a body or `NonManifoldResult` (ADR 0524).

Edit (2027-01-02): PR #PRNUM answers walls that face the same way too, so the same holds where the rim runs in a wall that faces as its own wall does, as where a thin ring stands in a hole of its bore's radius: beside a touch, the union is `NonManifoldResult` and the other calls give bodies.
