## PR #269 — 2026-12-15

Task G1, part 2 (`Curve::moved`), following part 1's `RigidTransform` ([PR-202](PR-202.md)).
- `moved` is a required trait method, as plan G1 decides. Rejected (plan G1): matching on records, which fails for a shape with no record; and a wrapper shape, which hides the concrete type that "is it a plane" style checks look for. Also rejected: a provided default that returns an error, the author's own option, because a new curve type could then stay unmovable without anyone noticing.
- The moved curve is built from its own fields, not through the public constructor. Rejected: the constructor, which re-checks extents against a tolerance the curve does not store, so a valid curve moved far enough could be refused for no reason (author's own reasoning).
- A line's direction is normalised again after each move, so that repeated moves cannot drift away from unit length.
Revisit: if a downstream crate needs to implement `Curve` without being able to move its shape, a default method could be added later without breaking anyone. Removing the requirement now would cost the guarantee that every curve can be moved, which G2 (`Body::transform`) relies on.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/269; docs/plan.md:1150-1160 (G1 decision: required trait method, rejecting matching on records and a wrapper shape); docs/design.md:407-409 (rigid moves keep each shape's type and parameter); crates/geometry/src/curve.rs:104-115 (`moved` as a required method, built from the curve's own data, not the public constructor); crates/geometry/src/line.rs:112-120 (direction normalised again after the move). The rejected provided default that returns an error, and the constructor route, are the author's own, no source.
