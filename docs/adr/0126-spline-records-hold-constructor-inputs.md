## PR #126 — 2026-12-13

Task 28, first PR: records of curves and p-curves.
- A spline record holds what the constructor takes: the knots as degree and a flat list, the points, and the weights. Rebuilding goes through `KnotVector::new` and the constructor. Rejected: `from_unclamped`, which would accept a vector that the shape refuses and change its knots; and a normalised form, which breaks the bit-for-bit promise.
- Splines come back bit for bit, signed zeros included. Rejected: a tolerance, which a spline has no use for and which would make `build` of a tiny curve fail as `Line` does.
- Weights are always written, even when all are 1. Rejected: leaving them out when equal to 1, which makes two spellings of one record and a default that must never change.
- The three builders return one `RecordError` that wraps `GeometryError` or `NurbsError`. Rejected: a `GeometryError` variant for spline faults, since `geometry` is below `nurbs` and cannot hold its error; and the error as text.
  Revisit: when a third crate has shapes to record; it is one more variant.
- `LoadError::Geometry` holds the `RecordError`. Rejected: a second variant for splines, which would make `topology` depend on `nurbs` only to name an error.
- The records own their lists, so they lose `Copy`. Rejected: an `Arc` of the shape in the record, which is cheaper to make but is not plain data. The cost is that `of` copies the lists, also where `validate()` and `step` only want the type.
  Revisit: if that copy shows in a profile; add a function that only names the type.
- Knots are a small record of their own, with the flat list the constructor takes. Rejected: distinct knots with multiplicities, which need a conversion each way.
- `records` depends on `nurbs`, and `nurbs` gets no `serde` feature. Rejected: serde on the `nurbs` types, since the saved form is the record and the types would then have two.
- Export refuses a spline by its name, with no catch-all arm in `shapes.rs`. Rejected: `NoRecord`, whose text would be false, since the spline has a record; and a catch-all arm, which would hide the next shape from the compiler.
  Revisit: when S4 writes splines.
- `validate()` still skips the winding of a loop with a `NurbsCurve2`, even a straight one. Rejected: judging splines here, which is task S8b.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/126; crates/records/src/lib.rs:67 (`KnotVectorRecord`) and :74 (built through `KnotVector::new`, crates/nurbs/src/knots.rs:99); crates/nurbs/src/curve.rs:72 (`from_unclamped`, rejected); crates/records/src/lib.rs:34 (`RecordError`) and crates/topology/src/record.rs:166 (`LoadError::Geometry`); crates/records/src/lib.rs:137 (`CurveRecord` derives no `Copy`); crates/records/src/lib.rs:151 (`NurbsCurve` variant) and :201 (tolerance not used for a spline); docs/design.md:593-595 (serde JSON record); docs/design.md:320-323 (`validate()` skips spline p-curves); docs/plan.md:414 (task 28); docs/plan.md:860 (S4, ticked: export now writes splines). The rejected options are the author's own, with no source.
