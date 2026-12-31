# 507. Curved contacts are searched for apart from the boolean

Status: accepted, 2026-12-31.

## Context

P5-38 has to answer a drum, a round hole or an oblique cut that is flush with a flat face. The first step is to find and label the contact of the circle or ellipse edge there, with no answer changing. A refusal names an edge and a face, and later steps can give a different fault for the same bodies.

## Decision

- The search for contacts takes a `curved` flag. The boolean passes `false`. Only tests pass `true`, until curved contacts are answered.
- With the flag, `check_lying` lets a circle or ellipse edge go on where the other face is a plane and they share a stretch, by the same test as for a straight edge. A closed curve that nothing cuts counts by its middle, since its two ends are one point.
- Without the flag, no stretches of a curved edge are looked for at all. The refusal of `check_lying` alone is not enough: at an exact threshold, rounding lets a rim past it, and its stretches then changed the fault of 48 calls in 120,000.
- A curved edge has stretches only in a flat face that it lies in. A rim in a cylinder's wall, a spline edge, a curved edge along an edge of the other body and a face that is not a plane stay `EdgeOnFace`.
- A closed edge (one vertex at both ends, by topology) comes back to that vertex, so a stretch may start and end at one vertex.
- Two stretches of one curved edge can have the same ends. They are keyed also by the parameter at which they start.
- A contact stores the parameters of a curved stretch. Its middle is taken from the curve there; a straight one's is half way between its ends. The check on what touches in a result uses that middle.
- A curved edge in a flat face can be an arc, with no test of how it leans.

## Rejected

- Searching in the boolean too and refusing curved contacts afterwards: a later step can fail first, with another fault or other names (the author's own).
- Relying on `check_lying` alone to keep curved edges out of the boolean's stretches: the sweep found calls where it does not (the author's own).
- Storing the middle point beside the range: it is the curve at the middle of the range, and two fields could disagree (the author's own).
- Keying curved stretches by their ends and names only, as straight ones: the two arcs between two vertices of one rim would be one (the author's own).
- Telling a closed edge by the distance between its ends: the topology says it with no threshold (the author's own).

## Consequences

- No boolean answer changes.
- The step that answers these passes `true`. `keep_off` and `new_arcs` still take a contact as the chord between its ends, and must take a curved one by its range first.
- A tilted rim whose far side is a rounding under the tolerance can be refused. At exactly the tolerance it is `TangentContact`.
- Revisit: curved contacts are answered; drop the flag in `crates/kernel/src/edge_contacts.rs` and `crates/kernel/src/new_vertices.rs`. Cheap, as all of this is private.

## Sources

- docs/plan.md, task P5-38.
- ADR 0494, ADR 0496, ADR 0497.
- `crates/kernel/src/edge_contacts.rs` (`all_stretches`, `stretches`, `EdgeContact::middle`, `is_arc`), `crates/kernel/src/new_vertices.rs` (`check_lying`), `crates/kernel/src/new_vertices/lying.rs` (`shares_a_stretch`), `crates/kernel/src/assemble.rs` (`check_contacts`).
- `crates/kernel/src/edge_contacts/tests/curved.rs`.

Edit (2026-12-31): PR #508 answers curved contacts in flat faces. "The boolean passes `false`. Only tests pass `true`" no longer holds: the boolean passes `true`, and only a test passes `false`. "`keep_off` and `new_arcs` still take a contact as the chord between its ends" no longer holds: both take a curved contact by its range of the curve. The Revisit line "curved contacts are answered; drop the flag" has come about, and the flag is kept on purpose, for the test that pins that no stretches of a rim are looked for without it.

Edit (2026-12-31): PR #PRNUM finds rims that run along rims. "A rim in a cylinder's wall, a spline edge, a curved edge along an edge of the other body and a face that is not a plane stay `EdgeOnFace`" no longer holds for the search: a circle edge along a circle edge that is one circle with it is found as a contact, also where the face is a cylinder's wall. `touching_contacts` still refuses each such contact as `EdgeOnFace`.
