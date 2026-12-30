# 495. Slanted-face oracle from quarter cells

Status: accepted, 2026-12-29.

## Context

P5-37 needs expected results for booleans of solids with slanted faces, from something that does not use the modeller. The cell oracle (`crates/test-bodies/src/cells.rs`) holds whole unit cells only, so it has no slanted face.

## Decision

`test_bodies::diagonal_cells` cuts each unit cell by both diagonals of its x-z square into four triangular prisms of unit length along y. A solid is a set of these quarters, and the operations are set operations. Whether a quarter is in a polygon is decided at its centroid in whole numbers (sixths of a unit), where the centroid is on no edge. Volume, lumps, Euler characteristic and manifoldness are counted exactly. Area is counted as whole numbers of each kind of face and then summed in `f64`. Lumps and manifoldness use face connection, as the cell oracle does. The component walk is shared with the cell oracle.

## Rejected

- Cut each cell into 24 tetrahedra by all its face diagonals, for slanted faces about any axis: more pieces and faces, and the cases of P5-37 slant about one axis (the author's own).
- Add a quarter index to `Cells` itself: it would change the type and the meaning of `volume` and `area` for every test that uses it (the author's own).
- Expected values from the kernel or from closed forms alone: the first is not independent, and the second does not give lumps and manifoldness for general pairs (the author's own).

## Consequences

Prisms run along y; a test turns a body with a frame for other directions. No cavity count or genus. See docs/enhancements.md.

Revisit: a test needs slanted faces about two axes; replace the four quarters by tetrahedra in `crates/test-bodies/src/diagonal_cells.rs`. Cheap: only tests use it.

## Sources

- `crates/test-bodies/src/cells.rs`, the cell oracle and its connection rule.
- docs/plan.md, task P5-37.