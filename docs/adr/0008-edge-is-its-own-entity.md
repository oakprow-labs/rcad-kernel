## PR #8 — 2026-12-11

`Edge` is a distinct arena type and holds the 3D curve. Rejected: folding it
into `HalfEdge.twin`, where the curve is either stored twice or on an
arbitrarily chosen twin, and an edge has no handle of its own for a stable ID
or a per-edge tolerance to attach to. A distinct `Edge` can also own more than
two halfedges if radial-edge is ever needed.

P-curves live on `HalfEdge` directly, as Parasolid attaches SP-curves to fins.
Rejected: a side table. Keyed by (edge, face) it is ambiguous on a seam; keyed
by (halfedge, face) the face is redundant, since a halfedge has only one, and
every operator must keep the table in step with the arena. The field itself
arrives with the 2D curve type in task 6a. Rejected: an optional or
placeholder field now, which would let a missing p-curve look valid.

An edge's `halfedge` is the one running along its curve. Rejected: a separate
direction flag, which could disagree with it.

A loop is bounded by either a lone vertex or a cycle of halfedges, as an enum.
Rejected: an optional halfedge, which loses the only link from a face to a
vertex that has no edges yet, the state MVFS creates.

Curves and surfaces are held as `Arc<dyn … + Send + Sync>`. Rejected: `Box`,
which cannot be shared by the two faces a split leaves on one surface, and
`Rc`, which would tie a body to one thread.

The arena is our own. Rejected: the `slotmap` crate, for a small amount of
code with no `unsafe`.

A slot whose 32-bit generation runs out is retired. Rejected: wrapping, which
makes old handles valid again, and failing the removal, which would block an
edit over a storage detail. Running out of 32-bit indices is an error from
`insert`.

Handles do not record their arena, so one used on another body is not
detected. Rejected: an arena ID in each handle, which makes every link larger
and needs a global counter to assign, against the design's rule on global
state.

Other crates get only shared references to a body's arenas, and entity fields
are crate-private. Rejected: public setters, which would allow wiring handles
outside Euler operators.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/8; `Edge` and its curve: crates/topology/src/entities.rs:127; `twin`: entities.rs:50; halfedge along the curve: entities.rs:134; p-curve in `HalfEdgeSide`: entities.rs:35-39; Parasolid attaching SP-curves to fins and OpenCascade p-curves: docs/design.md:253-255; design.md:233 and :264 (halfedge over radial-edge); `LoopBoundary`: entities.rs:170; `Arc<dyn ...>` fields: entities.rs:39, 129; generation retirement: arena.rs:94-96; `insert` returns Result: arena.rs:71; `Handle` fields: handle.rs:31-33; global state rule: design.md:588-589; shared-reference accessors: body.rs:123-143. Rejected alternatives are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/8; `Edge` and its curve: crates/topology/src/entities.rs:127; `twin`: entities.rs:50; halfedge along the curve: entities.rs:134; p-curve in `HalfEdgeSide`: entities.rs:35-39; Parasolid attaching SP-curves to fins and OpenCascade p-curves: docs/design.md:253-255; design.md:233 and :264 (halfedge over radial-edge); `LoopBoundary`: entities.rs:170; `Arc<dyn ...>` fields: entities.rs:39, 129; generation retirement: crates/topology/src/arena.rs:94-96; `insert` returns Result: crates/topology/src/arena.rs:71; `Handle` fields: handle.rs:31-33; global state rule: design.md:588-589; shared-reference accessors: crates/topology/src/body.rs:123-143. Rejected alternatives are the author's own, no source.
