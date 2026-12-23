## PR #356 — 2026-12-22

P4-21, part 3: `build_layered` makes a sheet with two open ends, of one or more layers, from `LayeredGeometry::sheet`. Rings of one or two edges follow in their own PR, so the task's box stays open.
- Without caps is a second constructor, `sheet(start, sides, end)`, and `with_layer` works on both. Rejected: `without_caps()` on a solid, for which the caller would have to make up two cap surfaces; and optional caps in `solid`, which changes a public function and allows one cap without the other.
  Revisit: the name is provisional until GP approves it. A body with one cap could be a further constructor, without breaking callers.
- A sheet is built as a solid is, with a side's surface standing in for each cap, and the two faces are then removed with one `Body::remove_faces`. The order of operators and the IDs are the solid's, less two faces and two loops. Rejected: a separate order of operators for sheets, which repeats the part that is easiest to get wrong; and `Body::remove_face` twice, which refuses a face with a hole, as the caps of P4-23 will have.
- The report has no entry for the caps and does not mark them removed, since that is for entities of an operand and there are none.
- A ring at an open end still gives both p-curves for each edge. The one with no face is not read, and the docs say to give the other again. Rejected: a ring type with one p-curve for the ends, which adds a public type and stops `with_layer` from turning an end into an inner ring.
- The builder does not judge which way a sheet faces. The rings may go either way round if the senses agree with them, and `Body::invert` turns the sheet over with its report still true.
- Rings always close, so a sheet from open sections is not covered; it is in docs/enhancements.md ("A layered sheet is always a closed band").
  Revisit: if P4-28 must loft open sections; add a constructor for a ring that does not close.

Sources: docs/plan.md:1439-1459 (P4-21: "Without caps it makes a sheet with free edges"); docs/plan.md:1471-1478 (P4-23, holes); docs/plan.md:1542-1553 (P4-28); docs/decisions/PR-350.md (the builder and its roles); crates/topology/src/boundary.rs (`remove_face`, `remove_faces`); crates/topology/src/euler.rs:16-25 (`EdgeGeometry`); crates/topology/src/invert.rs (`invert` keeps every ID); crates/kernel/src/report.rs (`mark_removed` is for operands); tests in crates/kernel/tests/layered_sheet.rs. The rejected options are the author's own, with no source.
