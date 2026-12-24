## PR #203 — 2026-12-13

Task B3, part 1, `Body::remove_face`, in the new `crates/topology/src/boundary.rs`.
- A pair of operators that remove and add one face, with a set form to follow. Rejected: creating free edges one at a time, which passes through states that fail `validate_structure()` (an open chain, a wire edge). The plan's decision.
- The removed face's halfedges are kept and made free, in the same `next` order. Rejected: deleting and rebuilding them, which renumbers halfedges and makes cap-after-remove inexact. Cheap to reverse.
- `remove_face` returns the halfedge its loop named. Rejected: returning `()`, which makes the caller search for the new cycle.
- One error, `EdgeWouldBeWire`, for both ways an edge is left with no face (its other side is already free, or on the same face: a seam or a spur). Rejected: `FreeHalfEdge`, which says the given halfedge is free; `EdgeInsideLoop`, which is about one loop; two variants, which have one remedy, removing the faces together.
- The checks run in a fixed order (hole, lone vertex, only face, wire edge, pinch), all before any change, and the order is part of the contract. Rejected: unordered checks, which make the error for a face with two faults depend on the code.
- The pinch check walks the fan round each vertex of the loop. Rejected: scanning every halfedge for a free one starting there, which is linear per vertex and quadratic over a chain of operations.
- The existing operators get no names for boundaries: `FreeHalfEdge` says enough, and `kill_edge_vertex` on the face side of an open edge returns `VertexHasOtherEdges`, which is true. This closes B1's Revisit and removes the enhancement. Rejected: new variants that tell a caller nothing more.
- `remove_face` has its own code; the set form will not be a wrapper of it, nor it of the set form. Rejected: one path with the single-face refusals in front, which would make this part depend on the set form. A test in the set form's PR will check that they agree.
- No change report from `topology`, since `kernel` depends on it.
  Revisit: if P6-1's callers need to know what was removed; `kernel` would diff two `Inventory` values, with no change in `topology`.
- The code is in a new file, `boundary.rs`. Rejected: `euler.rs`, already long. Cheap to reverse.
- Prior art: none consulted. The open-shell Euler-Poincaré formula is the one in docs/design.md.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/203; docs/plan.md:614 and :636-638 (task B3, the pair of operators, creating free edges one at a time rejected); crates/topology/src/boundary.rs:31 `remove_face`; :38-57 (the checks, in the stated order); :62 (halfedges made `Free`); :150 `remove_faces`; crates/topology/src/error.rs:50-52 (`EdgeWouldBeWire`, `PinchedBoundary`); docs/design.md:274-280 (open-shell Euler-Poincaré formula). The rejected deleting and rebuilding of halfedges, returning (), the other error names, unordered checks, a full halfedge scan, one shared code path, and euler.rs are the author's own, no source.
