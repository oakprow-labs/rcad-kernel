## PR #168 — 2026-12-13

Task G5, part 3, records and STEP.
- A record holds constructor inputs, not the tolerance, as for every shape. Rejected: storing the tolerance in `SurfaceRecord::Cone` alone.
- STEP export refuses a cone with the existing `ExportError::Unsupported`. Rejected: a `Cone` variant of the error, which G6 and G7 would copy.
  Revisit: when G9 writes cones to STEP; remove the refusal in crates/step/src/shapes.rs and its test. Cheap to reverse.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/168; the record rule that constructors normalize, so records hold constructor inputs, at crates/records/src/lib.rs:16-19; the cone build passing the tolerance to `Cone::new` at crates/records/src/lib.rs:376-385; the refusal with `ExportError::Unsupported` at crates/step/src/shapes.rs:143-148, tested by `a_cone_face_is_unsupported_and_names_the_face` at crates/step/tests/export_unsupported.rs:39; G9 (cones to STEP) at docs/plan.md:1046. The rejected tolerance in `SurfaceRecord::Cone` alone and the rejected `Cone` error variant are the author's own, no source.
