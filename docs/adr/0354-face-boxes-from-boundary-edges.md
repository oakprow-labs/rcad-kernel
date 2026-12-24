## PR #354 — 2026-12-21

P5-21, which faces can meet. A face's box is the union of the boxes of its edges' curves and its vertices, grown by the largest tolerance among the operation, those edges and those vertices. This is enough on a plane, and on a cylinder because the ruling through any point of the face reaches the boundary on both sides, so the point is between two boundary points. Rejected: the surface's own box, which covers its whole domain (a test body's cap plane reaches twice its radius); and sampling the face, which can miss an extreme.

Two faces can meet when their grown boxes are at most (`<=`) the larger of their tolerances apart on every axis. So with no stored tolerance, two flat ends can meet up to three tolerances apart: one for how far each boundary curve may be from its face, and one for the contact. Rejected: comparing the boxes before growing them, which can drop a pair whose surfaces touch while their edge curves are each almost a tolerance away. A pair too many costs an intersection that finds nothing; a pair too few is a wrong result.

A face on any other surface is refused by name. Rejected: falling back to the surface's whole box, which the plan rules out, for bodies that the boolean refuses anyway.

The pairs are found by a sweep along x, and returned in the order of the faces' IDs, so that the result does not depend on storage order. Rejected: testing every pair, which is the tests' oracle; and a tree of boxes, which is more code than the sizes in scope need so far.

The rejected options are the author's own, with no outside source.

Revisit: when P5-59, P5-68 and P5-71 admit other surfaces, `extent_of` needs a box for a face that bulges past its edges (a sphere, a torus, a spline). Cheap to change: the module is crate-private.

Sources: docs/plan.md, P5-21; docs/design.md, "Tolerance model", tier 2 (comparison at the larger tolerance), and geometric validity (distances judged at the larger tolerance of the entities compared); crates/topology/src/geometric.rs (`validate_geometry`: how far a curve may be from its surface and its vertices); docs/enhancements.md, the entry from PR #300 (a surface's domain runs past its faces); crates/kernel/src/face_pairs.rs.
