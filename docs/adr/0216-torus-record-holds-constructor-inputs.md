## PR #216 — 2026-12-13

Task G7 part 4, the torus record and STEP. `SurfaceRecord::Torus` holds the constructor inputs and no tolerance; `build` re-runs `Torus::new` with the caller's tolerance. STEP export refuses a torus with the existing `ExportError::Unsupported`, tested in a new file so G6 and G7 do not both edit `export_unsupported.rs`. Rejected: a tolerance in the record (the shape stores none); a torus-specific export error.
Revisit: when G10 writes `TOROIDAL_SURFACE`; remove the refusal arm in crates/step/src/shapes.rs and its test file. Cheap.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/216; crates/records/src/lib.rs:247 `SurfaceRecord`, :276 `Torus` variant, :387-395 (`build` re-runs `Torus::new` with the caller's tolerance), :478 `build`; crates/geometry/src/torus.rs:43 (`Torus` holds no tolerance); crates/step/src/error.rs:93 `ExportError::Unsupported`; crates/step/src/shapes.rs:150 (the refusal arm). The rejected torus-specific export error is the author's own, no source.
