# 521. A touch is judged by the gap along one direction, and the bend says who is outside

Status: accepted, 2027-01-01.

## Context

P5-41 answers bodies whose faces touch along a line. Before any answer changes, the kernel has to tell whether two planes or cylinders touch, where, and which face is outside the other. Both faces leave the line in one direction, so the order of directions at a contact cannot tell that.

In the sweep of `tangent_oracle.rs`, part 3 stands for touches inside both faces, 5 for a touch with a crossing beside it, 6 for caps flush with a face of the other solid, and 7 for the round end on a box.

## Decision

- The surfaces are judged on their carriers, over the heights of their patches. Only the tolerance of the call counts.
- A plane and a cylinder, or two cylinders, are judged only where `intersect_surfaces` would take the axis as lying along, or the axes as parallel, by the same rule.
- The gap is measured along one fixed direction at both ends of the shared heights. Along a fixed direction it is linear in the height, so two ends are enough. It is a touch if the gap is strictly under the tolerance at both.
- The gap of walls outside each other is the offset of the axes along that direction less the two radii. Of one wall in another it is the difference of the radii less that offset, and then the radii must differ by the tolerance or more, and neither end may cut the tolerance or more deeper to another side.
- Shared heights of no length count, and so do heights that miss by strictly under the tolerance.
- A face is outside the other solid if its curvature across the line, taken along the other face's outward normal, is larger than that face's.
- The band is the arc round the thinner cylinder from the line to where the two are the tolerance apart, from the exact distance of a point of one circle to the other, at the nearer end.
- This change alters no answer: the boolean asks, and still reports `TangentContact`.

## Rejected

- The least distance between the surfaces: it is not linear in the height, so walls can be within the tolerance at both ends and the middle and further apart between them (the author's own).
- Each rim's own nearest point: for nested walls that lean, the two can be at different angles (the author's own).
- Telling the outer face by the directions at the line: they are the same for both faces (the author's own).
- `intersect_surfaces` for the line: it would fit the curves of crossing cylinders a second time (the author's own).
- The small-angle width, `sqrt(2 (T - g) / k)`: it does not hold where the radii are a few tolerances apart (the author's own).
- Counting stored tolerances: a touch that only they make stays refused (the author's own).

## Consequences

- The rule for "along" and "parallel" is written twice, here and in `intersect_surfaces`. A change to one has to reach the other; a test compares them.
- Limit: for a plane and a cylinder the gap is `q - r`, while the rim of a leaning cylinder reaches only `r cos(lean)`; the difference is up to `r T^2 / (2 h^2)`, as large as the tolerance `T` only for a very wide, very short drum (for example `r` 2000 mm and `h` 0.1 mm at `T` = 1e-5 mm). Two cylinders, wide and short, that lean have a like one: their gap is taken along the axis of the wider, and along the other axis it differs a little.
- The band grows as the square root of the tolerance over the curvature, and can be wide: 0.2 mm for a radius of 2000 mm at a tolerance of 1e-5 mm. Nothing may take it as small beside a face.
- Revisit: if a touch that only stored tolerances make should be answered; `touch` in `touch.rs` would take the entity's tolerance.
- The result is read by nothing but tests so far, so changing it costs little.

## Sources

- `crates/kernel/src/touch.rs`
- `crates/kernel/src/new_vertices.rs` (`meet`)
- `crates/intersect/src/surfaces.rs` (`intersect_surfaces`), `surfaces/plane_cylinder.rs`, `surfaces/cylinder_cylinder.rs`
- `crates/kernel/src/assemble/tests/tangent_oracle.rs`
- docs/plan.md, P5-41
