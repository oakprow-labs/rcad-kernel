## PR #234 — 2026-12-14

B5, STEP import of open shells. A free halfedge has no entity in the file, so
no name: it gets a new ID above every restored one (highest name plus 1, 2,
...) in the order its edge is first met, and with fresh IDs it comes after
every entity of the file. Rejected: packing a second ID into the `EDGE_CURVE`
name (`rcad:<edge>:<free>`), which other tools would not keep and which would
read as no name, sending the whole file to fresh IDs.
- A two-sided sheet reads as a sheet with both faces. Rejected: merging the
  two faces into one with a boundary, a repair nobody asked for.
- A pinched boundary is `ImportError::Invalid { fault: PinchedBoundary,
  keyword: "VERTEX_POINT" }`, found while linking the free cycles. Rejected: a
  new `ImportError` variant; leaving it to `from_record`, which names only the
  shell.
- No room above the highest name for the free halfedges: fresh IDs for the
  whole body, as design.md says for unusable names. Rejected: failing with
  `TopologyError::IdsExhausted`, since the source is not exhausted.
- The kind comes from the model (`SHELL_BASED_SURFACE_MODEL` is a sheet on
  either shell type, `MANIFOLD_SOLID_BREP` a solid). Rejected: deriving it from
  free edges, which would read a closed surface model as a solid.
Revisit: if a free halfedge's ID must survive a round trip, write the IDs in a
side entity; a change in `crates/step/src/import/assemble.rs` only, cheap now,
but B6's golden files would change once they exist.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/234; crates/step/src/import/assemble.rs:84 `stable_ids` (fresh IDs above the highest name); crates/step/src/import/model.rs:138 (`free`, order of first met edges), :142 (kind from the model), :628 (`link_free`, pinched boundary at :639); docs/design.md:664-668 (fresh IDs when names are unusable); crates/topology/src/stable_id.rs:73 (`next_id` and `IdsExhausted`); crates/step/tests/import_open.rs:1016 (two-sided sheet). The rejected packing into the EDGE_CURVE name, new ImportError variant, merging two faces and deriving the kind from free edges are the author's own, no source.
