## PR #218 — 2026-12-13

Task S1, `Body::invert`: turns the whole body inside out in one step. The whole-body rule is already recorded, in the 2026-12-12 Edit of PR #72's entry. Sources: design.md's DCEL and inversion sections, and Mäntylä (1988) for the operator structure.
- A halfedge takes its twin's old origin and swaps `next` and `prev`, and an edge's own halfedge and a vertex's outgoing halfedge become their twins. Rejected: leaving `Edge::halfedge` as it was, because design.md says it runs along the curve and `validate()` would read every p-curve from the wrong end. Also rejected: picking the edge's halfedge by comparing the curve's start with vertex positions, which uses geometry for a question of structure. The plan's bullet does not mention the edge and vertex links.
  Revisit: if the owner wants the plan's bullet reworded to match (protected file). Cheap to reverse: one file, crates/topology/src/invert.rs.
- A `Body` method in its own file, `src/invert.rs`, returning `Result<(), TopologyError>`, and every read happens before any write. Rejected: putting it in `euler.rs` (already long); a free function (operators are `Body` methods); returning an inverted copy (new handles and IDs); an infallible method using `expect` (a panic in library code); validating first (no operator does a full pass); snapshot and rollback (it would undo writes that cannot have started).
- Three read places: each twin, each vertex's outgoing halfedge and each edge's halfedge. Faces come from the face list, so a dangling `Loop::face` is not an error. Rejected: following `loop.face` to find faces, which adds a failure place for a link `invert` does not need.
- No "inverted" flag on `Body` and no change report. Rejected: a flag, because the senses already say it and a flag would need a record field. Also rejected: returning P6-1's report, because `Report` is in `kernel`, which depends on `topology`.
  Revisit: if a feature step exposes inversion on its own; wrap it in `kernel`, with no change to `invert`.
- Whole body only, so one shell cannot be turned over on its own.
  Revisit: if import repair needs one shell turned over; add `invert_shell(shell)` beside `invert` in crates/topology/src/invert.rs, which is additive. The entry is in docs/enhancements.md.

