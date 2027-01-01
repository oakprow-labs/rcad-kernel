# 508. Curved edges in flat faces are arcs, told apart by their parameters

Status: proposed, 2026-12-31.

## Context

The search for contacts already found and labelled circle and ellipse edges that lie in flat faces, but the boolean did not ask for them. Two pieces of one rim can have the same two ends, and a chord between the ends says nothing about where a rim runs.

## Decision

- The boolean takes the contacts of circle and ellipse edges in flat faces.
- The arc's edge takes the closed-form p-curve on the plane. Its gap to the curve is measured at the ends of the arc and where its height over the plane turns. From the tolerance up it is stored on the edge; past the growth limit the call is `ToleranceExceeded`.
- The cut piece of a curved edge is the one whose domain holds the middle of the contact's range strictly inside.
- A piece of the curve of a flat face and a wall is no arc if its middle is within the guard band of a contact's edge (`<=`) and within the contact's range, both ends included.
- A point that places a group is kept off the touched part of the curve itself.
- The private flag that turns the curved search off stays, for the test that pins it.

## Rejected

- Finding the piece by its two ends, as for a straight edge: two arcs of one rim share them (the author's own).
- Measuring the piece of a wall's curve against the chord of the contact: a chord of a rim is inside the circle, and a closed rim has none (the author's own).
- Keeping off chords of the rim: they lie inside the circle by their sagitta (the author's own).
- Sampling the p-curve's gap at even steps: it can understate the peak, and the turns of the height are known in closed form (the author's own).
- Lifting equal rims here: a curved edge along a curved edge is not taken. It belongs with stacked cylinders, P5-39 (docs/plan.md).

## Consequences

- Flush and standing drums, round holes and oblique cuts on flat faces are answered. Some calls that were `EdgeOnFace` are now another typed refusal.
- A rim of the second body drawn inside a face of the first is a piece of it with a new ID, as a straight edge is.
- Flat caps that share a whole rim, rims in walls and spline edges stay refused.
- The overlap of two faces is still found from 32 straight pieces along a curved rim, so a very thin overlap can be missed and the call refused.
- Round rims that cross on one plane can take seconds in a release build; docs/enhancements.md records it.
- Revisit: a model needs equal rims; P5-39 lets a rim lie in a wall's carrier in `check_lying` and makes an arc of two circles. Cheap, as all of this is private.

## Sources

- docs/plan.md, tasks P5-38 and P5-39.
- ADR 0494, ADR 0496, ADR 0497, ADR 0501, ADR 0506, ADR 0507.
- `crates/kernel/src/arc_edges.rs` (`edge_in_face`, `piece`, `stored`, `pcurve_on_plane`), `crates/kernel/src/new_arcs.rs` (`rims`, `is_rim`), `crates/kernel/src/edge_contacts.rs` (`edge_contacts`, `keep_off`), `crates/kernel/src/face_groups/inside.rs` (`keep_off_curve`).
- `crates/kernel/src/assemble/tests/drums_on_planes.rs`.

Edit (2026-12-31): PR #512 removes the slowness of round rims that cross on one plane that is named above: `locate_in_face` halves a circle or an ellipse p-curve only next to the point. The entry in docs/enhancements.md now records what is left, spline p-curves.

Edit (2026-12-31): PR #513 adds a limit to when a piece is a rim's. The foot of a middle past an end of an arc edge is clamped to that end, which dropped short real arcs beside a contact. The middle must also be less than half the linear tolerance from its foot along the edge. Both ends of the contact's range stay included.

Edit (2026-12-31): PR #514 does the same for spline p-curves, so they are no longer what is left. The entry in docs/enhancements.md now records the flattening of a boolean that has no point to stay clear of.

Edit (2027-01-01): PR #512 removed the entry of docs/enhancements.md on round rims that cross on one plane, which Consequences still names (commit 10287619). With PR #514 as well, the slowest such boolean of a sweep fell from 65 s to 0.2 s, and what is left is recorded there under "Booleans still halve every curved p-curve all round".
