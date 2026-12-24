## PR #235 — 2026-12-14

T1, part 2. A linear tolerance only, as `Option<f64>` fields on `Vertex` and `Edge`. Rejected: a whole `Tolerance` per entity, since nothing uses a per-entity angle; a side table, which can fall out of step with the arena.
Revisit: if a per-entity angular value is needed; change the field to `Option<Tolerance>` in crates/topology/src/entities.rs and the records. Breaking for both.
- A setter stores a value below the session's as given. Rejected: dropping it to `None`, which needs the session tolerance the body does not have, and loses the value if that tolerance later changes.
  Revisit: if stored values must stay minimal; normalise in `set_vertex_tolerance` and `set_edge_tolerance` in crates/topology/src/body.rs. Cheap.
- `from_record` refuses a bad value with `LoadError::InvalidTolerance(id)`, before the edge's curve is built. Rejected: loading it as `None`, which hides a corrupt file.
- The record field is public and declared last; JSON leaves it out when `None`. Rejected: `#[non_exhaustive]` on the records, which would forbid the `step` crate's struct literals.
  Revisit: if records keep gaining fields; mark them non-exhaustive and add constructors, which breaks every literal.
- The plan's split and merge rule is documented, not implemented: no operator splits an edge or merges entities yet (enhancements.md).

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/235; crates/topology/src/entities.rs:12 and :130 (`tolerance` fields); crates/topology/src/body.rs:97 and :112 (setters); crates/topology/src/error.rs:74 (`InvalidTolerance`); crates/topology/src/record.rs:171 (`LoadError::InvalidTolerance`), :379 and :407 (`from_record` checks), :54 and :96 (public record `tolerance` fields); docs/design.md:51 (per-entity tolerance as a shared track); docs/enhancements.md:414 (no operator splits an edge or merges entities). The rejected per-entity `Tolerance`, side table, dropping to None, loading as None and non_exhaustive records are the author's own, no source.
