# 502. The four sides of a contact are labelled, and parity counts the labels

Status: accepted, 2026-12-30.

## Context

P5-38 answers booleans of bodies with faces on one plane. The later steps need to know, at each contact, where each of the two faces of each body goes as seen from the other body. A region of overlap also breaks the old parity rule, "an even number of arcs at each vertex": a flush corner has three.

## Decision

- Each face side of a contact is `Inside`, `Outside` or `On { same }`. Left and right are those of the first body's edge if the contact has one, else of the second's.
- About the edge, against its direction, a solid lies from its left face to its right face. A direction met before the right face is `Inside`. Only signs of cross and dot products are compared.
- A contact is an arc if any side is `On`, or if the two labels of a body differ.
- `overlapping` stays the only definition of faces on one another: they leave the contact the same way and are strictly under the call's tolerance apart wherever one is over the other. Stored tolerances do not widen it, and there is no angle limit.
- Faces that are tilted and nearly flush beyond that stay `TangentContact`.
- Overlapping cylinder walls stay `EdgeOnFace` until P5-39.
- For each body and vertex, the new arcs plus the `Inside` labels are even, and so are the new arcs plus the `Outside` labels.
- Overlaps are still refused. The task lands in several parts, and this one changes no answer.

## Rejected

- Counting the `Inside` labels only: an overlap that was read as `Outside` passes it (the author's own).
- Angles from `atan2`: rounding can then disagree with the sign-only order that decides whether two bodies cross (the author's own).
- Widening the overlap test by stored tolerances, or adding an angle limit: a tilt of one tolerance over a face is far more than the angular tolerance, and the gap already bounds it (the author's own).
- A new error, `CoincidentFaces`, for overlapping walls now: it would change an answer for a case that P5-39 solves (the author's own).
- Mending the test for faces at a right angle in this change: it turns refusals into answers (the author's own).

## Consequences

- "Leave the contact the same way" is the sign of one dot product. For faces at a right angle it is zero but for rounding, so in a turned placement they can be taken to overlap and be labelled `On`. Such a call is refused as `EdgeOnFace`, as before. This has to be mended before a refusal of an overlap is lifted (docs/enhancements.md).
- Once any pair of faces at a contact is `On`, the tangent check is left out for the other pairs too. A second pair of directions that are one, such as a plane against a tangent wall, would get an arbitrary `Inside` or `Outside`. No case that reaches this is known: a half drum sunk flush against the side of a cube is refused earlier, as `TangentContact`. The parts that lift the refusal have to look at it.
- A contact of two bodies on one surface, such as a box and its copy, has `On` on all four sides. Read wrongly as `Outside` on all four, it still passes both sums. The comparison of face groups with the labels has to catch that.
- Revisit: if tilted, nearly flush faces are refused too often for imported parts; the test is `overlapping` in `edge_contacts.rs` and the tangent check before it in `new_vertices.rs`.
- Revisit: the split into parts costs nothing to change.

## Sources

- `crates/kernel/src/edge_contacts.rs` (`judged`, `labels`, `overlapping`)
- `crates/kernel/src/new_arcs.rs` (`new_arcs`)
- docs/plan.md, P5-38 and P5-39

Edit (2026-12-30): PR #PRNUM sets a limit on the angle after all. Faces are on one another only if their directions at the contact are strictly within 60 degrees, which mends the case of faces at a right angle. See its file.
