## PR #351 — 2026-12-21

- **The marker** is data on an on-face halfedge (a p-curve and `reversed`), with no stable ID and no effect on counts. Rejected: an entity, and the two flagged edges that design.md rejects (plan.md P4-18, design.md "Degenerate boundaries").
- **Stored in the on-face side**, so a free halfedge cannot hold one. Rejected, the author's own: a separate field on `HalfEdge`, which would let a free or re-surfaced halfedge keep a stale p-curve.
- **`reversed: bool`**: `false` runs the p-curve from the start of its domain (where the previous halfedge ends) to its end (where this one starts). Rejected, the author's own: a two-value direction enum, one more public name. Named `CollapsedSideMarker` to keep it apart from `construct::CollapsedSides`.
  Revisit: the names and the flag are public API; changing them after release breaks callers (crates/topology/src/entities.rs).
- **`record()` refuses a marked body** with `NoGeometryRecord` until P4-19 adds the field. Rejected, the author's own: saving without the marker, which loses data silently; a new error variant that would be dead after P4-19.
  Revisit: P4-19 removes the refusal in crates/topology/src/record.rs.
- **The remover returns `Ok(None)`** where there is no marker, free halfedges included. Rejected, the author's own: an error for that case.
  Revisit: adding an error later would break callers that rely on `Ok(None)`.
