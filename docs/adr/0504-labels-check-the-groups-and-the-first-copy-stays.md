# 504. The first copy is kept where faces are on one another, and the labels check the groups

Status: accepted, 2026-12-30.

## Context

P5-38 answers booleans of bodies with faces on one plane. The earlier part labels each face at a contact as inside, outside or on a face of the other operand. The choice of groups ([PR 447](0447-a-table-says-which-groups-are-kept.md)) knows only inside and outside, and refuses a point on the other body. The parity count of the arcs does not see a contact whose overlap was read as outside, when a body and its copy are combined. `touching_contacts` still refuses every overlap, so no answer changes here.

## Decision

- **Two more sides, on with both solids on one side and on with one on each side.** Only the first operand's copy can be kept: the first kind in a union and an intersection, the second kind in a subtraction.
- **A point on a face of the other operand is accepted only for a listed pair of faces,** the point's own and the one it is on. The list comes from the contacts. A point on anything else stays `OnOther`.
- **Each group is compared with the label of each of its contact arcs.** A mismatch is `ChooseError::Mislabelled`, which names the face.
- **In a subtraction, the two points of a group and the labels must give the same choice, not the same side.** In a union and an intersection they must give the same side.
- **The check that the two sides of an arc differ stays,** except on arcs where faces are on one another, where both sides can rightly be on.
- **A split operand holds the labels by halfedge,** and the pairs by the IDs of the faces in the operands.
- **The facing of a listed pair is read from the first operand's labels,** which are never turned round, since the arc's curve runs as the first operand's edge does where there is one.

## Rejected

All are the author's own.

- Accepting a point on any face of the other operand and taking the side from the normals: a point within the tolerance of a shallow face would be placed wrongly.
- Taking the side of a group from its labels alone, with no point: the labels and the points are two separate answers, and each checks the other.
- Comparing sides in a subtraction too: it refuses groups that are treated the same either way.
- Labels in a list parallel to the arcs: removing or reordering an arc would give it another arc's labels.

## Consequences

- A contact that is left out between two faces that are both on the other operand is not seen here: the faces join into one group that is rightly on. The parity count does not see it either. `new_arcs` refuses it before, since the line that the contact covered then has its middle on a boundary (`MidpointOnBoundary`).
- In a subtraction, a wrong label that leaves the choice the same is not reported.
- The part that answers stacked bodies only has to let the contacts through.

Revisit: the facing from the first operand's labels, if the labels of the first operand are ever turned round; keep it with each pair in `OnPairs`. Cheap: nothing public depends on it.

## Sources

- docs/plan.md, P5-38.
- [PR 447](0447-a-table-says-which-groups-are-kept.md), [PR 501](0501-two-edges-on-one-line-that-the-bodies-cross-along-are-one.md), [PR 502](0502-label-the-sides-of-a-contact.md) and [PR 503](0503-faces-on-one-another-within-sixty-degrees.md).
- crates/kernel/src/face_groups/choose.rs (`choice`, `groups_alike`, `side_of`) and crates/kernel/src/edge_contacts.rs (`keep_off`).
- Tests: crates/kernel/src/face_groups/tests/choose.rs and overlaps.rs, and crates/kernel/src/new_arcs/tests/labels.rs.
- No other kernel was consulted.
