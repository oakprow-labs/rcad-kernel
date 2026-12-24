## PR #47 — 2026-12-12

A shape's bounding box that overflows reports `Overflow`, as its `evaluate`
does. `NonFiniteBoundingBox` is left for corners passed in non-finite.
Rejected: keeping `NonFiniteBoundingBox` for shapes, which blamed the input
for an overflow the shape caused, and was not what line and plane boxes did.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/47; crates/geometry/src/circle.rs:117 and :141 (Circle::bounding_box via arc_bounding_box, finite check); crates/geometry/src/cylinder.rs:105-111 (Cylinder::bounding_box); crates/geometry/src/vector.rs:49-53 (finite, returns Overflow); crates/geometry/src/bounding_box.rs:20 (NonFiniteBoundingBox kept for non-finite corners); crates/geometry/tests/shapes/overflow.rs:198 and crates/geometry/tests/shapes/circle.rs:146 (overflowing box fails with Overflow). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/47; crates/geometry/src/circle.rs:117 and :141 (Circle::bounding_box via arc_bounding_box, finite check); crates/geometry/src/cylinder.rs:105-111 (Cylinder::bounding_box); crates/geometry/src/vector.rs:49-53 (finite, returns Overflow); crates/geometry/src/bounding_box.rs:20 (NonFiniteBoundingBox kept for non-finite corners); crates/geometry/tests/shapes/overflow.rs:198 and crates/geometry/tests/shapes/circle.rs:146 (overflowing box fails with Overflow); https://github.com/oakprow-labs/rcad-kernel/pull/41 (line and plane boxes already report `Overflow`, which the rejected `NonFiniteBoundingBox` for shapes would contradict).
