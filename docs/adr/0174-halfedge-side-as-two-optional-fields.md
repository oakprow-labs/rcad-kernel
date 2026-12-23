## PR #174 — 2026-12-13

B2, records. Decision named by the plan: how the record holds a halfedge's side.
- A halfedge record has two `Option` fields, `parent_loop` and `pcurve`, and loading checks that they agree. Rejected: a record enum `side: Side { OnFace {..}, Free }`, which changes the JSON of every halfedge on a face; the plan asks for the fields to be left out when absent.
  Revisit: when the JSON format gets a version; change `HalfEdgeRecord` to the enum in `topology/src/record.rs` and read the old shape too. Breaking again for code that reads the record fields.
- A missing key loads as `None` (`serde(default)`), so a halfedge with both keys missing is free. Rejected: requiring an explicit `null`, which changes no saved file and only moves the error. A halfedge wrongly left free fails `validate_structure()` (its loop no longer closes). Cheap to reverse: it is the serde attribute.
- Two load errors, `LoopWithoutPcurve` and `PcurveWithoutLoop`. Rejected: one mismatch variant, which does not say which field is missing; a `TopologyError`, since the record is wrong, not the body.
- `HalfEdgeSide::Free` loses its `expect(dead_code)`, because `from_record` makes one. Rejected: keeping it, which fails clippy as an unfulfilled expectation.
- `export_body` is not changed to refuse an open body; its doc says so. Rejected: a new `ExportError` variant now, which is breaking (the enum is exhaustive) while B6 replaces the rule.
  Revisit: if B6 slips; add the variant in `step/src/error.rs` and the check in `step/src/export.rs`.
Edit (2026-12-14): `ExportError` is now `#[non_exhaustive]` and has the variant `SolidWithoutVolume` (B7), added on GP's go-ahead as one breaking step; a later variant, such as one for a solid with free edges, breaks nobody.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/174; the two `Option` fields with `serde(default)` at crates/topology/src/record.rs:71-80; `LoopWithoutPcurve` and `PcurveWithoutLoop` at :173-175; the side check in `from_record` at :394-401; `HalfEdgeSide::Free` at crates/topology/src/entities.rs:42; free halfedges at docs/design.md:244-247; `LoopNotClosed` at crates/topology/src/validate.rs:47; the `export_body` doc on free halfedges at crates/step/src/export.rs:45-46; `ExportError` (`#[non_exhaustive]`) at crates/step/src/error.rs:76 and `SolidWithoutVolume` at :100. The rejected side enum, explicit null, one mismatch variant, `TopologyError`, and keeping the `expect` are the author's own, no source.
