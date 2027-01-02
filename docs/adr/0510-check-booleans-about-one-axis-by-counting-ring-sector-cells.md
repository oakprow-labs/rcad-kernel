# 510. Check booleans about one axis by counting ring sector cells

Status: accepted, 2026-12-31.

## Context

Booleans of drums, rings and wedges on one axis are about to answer more pairs, with faces on one cylinder. Their results need an expected volume, area and fault that does not come from the kernel.

## Decision

- A solid is a set of cells: one unit ring step, one of 12 sectors, one unit height step. Booleans are set operations, and volume and area are counted in closed form.
- A result touches itself if, at some cell corner, the cells inside round it are not face-connected among themselves, or those outside are not. A corner on the axis takes all sectors. It has a cavity if an empty cell cannot be reached from outside through cell sides.
- A call must give a body with the counted volume and area, or `NonManifoldResult` or `VoidResult` only where the cells say so. When both are due, either is accepted, as their order is not promised. `EdgeOnFace` is accepted for now.
- The oracle is in `test-bodies`. The builder is in the kernel's tests, because it needs `extrude_solid` and a subtraction.

## Rejected

- Accepting any `NonManifoldResult` or `VoidResult`: a refusal of a sound result would pass (the author's own).
- Separate checks for edges, the axis and points: the one check at corners covers them, as `Cells::is_manifold` does for boxes (the author's own).
- Comparing only the two operand orders, or only the identities between union, intersection and difference: a fault shared by all calls would pass (the author's own).

## Consequences

- Only radii and heights in whole units and angles in steps of 30 degrees are described. Seams of full turns and the placement vary freely of that.
- The random pairs give no result with a cavity; one hand-made case covers it.
- Revisit: when a task answers more of these pairs; take its faults out of `not_yet_answered` in `crates/kernel/src/assemble/tests/ring_sectors.rs`. Cheap to change.

## Sources

- crates/test-bodies/src/cells.rs (the same method for boxes)
- crates/kernel/src/boolean.rs (the faults, and that their order is not promised)

Edit (2027-01-02): PR #PRNUM answers every pair of the sweep that `not_yet_answered` excused, so that function is gone from `crates/kernel/src/assemble/tests/ring_sectors.rs` and no `EdgeOnFace` is allowed there any more.
