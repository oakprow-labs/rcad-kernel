## PR #63 — 2026-12-12

Task 23, the owner's decision: the record enums move to a new `records` crate above `geometry` and `nurbs`, and `nurbs` is a crate of its own, so the compiler enforces both boundaries. `records` recognises shapes by downcasting through `as_any()`. Rejected:
- NURBS as a module of `geometry`: cheaper now, but its boundary holds only by convention, and a later split moves more;
- a `record()` method on each trait: it would need `geometry` to depend on the crate above it;
- a visitor trait: more code for the same effect;
- PR #33's open registry: shapes found by name at run time.
The JSON format is unchanged: record tags are shape names, not paths.

Edit (2026-12-12): Revisit: if third-party shapes must serialize without a `records` change, add an open variant or a registry inside `records`; the JSON tags stay shape names, so saved files keep loading.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/63; docs/design.md:966-989 (records rationale and the four rejected options, including PR #33 at https://github.com/oakprow-labs/rcad-kernel/pull/33); docs/design.md:920-924 (crate layout); docs/plan.md:339 (task 23a); crates/records/src/lib.rs:4 and :140 (`CurveRecord`), :168 (`downcast_ref`), :247 (`SurfaceRecord`); crates/geometry/src/curve.rs:102 and crates/geometry/src/surface.rs:131 (`as_any` on the shape traits). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/63; docs/design.md:966-989 (records rationale and the four rejected options, including PR #33 at https://github.com/oakprow-labs/rcad-kernel/pull/33); docs/design.md:920-924 (crate layout); docs/plan.md:339 (task 23a); crates/records/src/lib.rs:4 and :140 (`CurveRecord`), :168 (`downcast_ref`), :247 (`SurfaceRecord`); crates/geometry/src/curve.rs:102 and crates/geometry/src/surface.rs:131 (`as_any` on the shape traits).
