## PR #129 — 2026-12-13

Task 28, third PR: the surface record. Task 28 is complete.
- The record holds the net as one flat list in the order `NurbsSurface::new` takes, `v` fastest. Rejected: a list of rows, which is easier to read in JSON but can be ragged and is a second shape for the same data. This settles PR #119's "before surfaces are saved": the order is now in files.
- The knots of each direction are a `KnotVectorRecord`, as for curves. Rejected: loose degree and knot fields, four of them on a surface.
- `u` knots are built before `v`, then the surface's own checks run. Rejected: checking both directions together, which would give an error the constructors never give.
- `SurfaceRecord` loses `Copy`, since it owns its lists. Rejected: an `Arc` of the surface in the record, which is not plain data.
  Revisit: if copying the lists shows in a profile.
- Export refuses the surface by name, with no catch-all arm, so the next shape is a compile error there. Rejected: `NoRecord`, which would be untrue.
  Revisit: S4, which also decides whether faces on one spline surface can enclose a volume.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/129; crates/records/src/lib.rs:259 (flat control net, `v` fastest, in the order `NurbsSurface::new` takes); crates/nurbs/src/surface.rs:79 (`NurbsSurface::new`); crates/records/src/lib.rs:368 (`u` knots built before `v`); crates/records/src/lib.rs:244 (`SurfaceRecord` derives no `Copy`); crates/records/src/lib.rs:290 (`of`, copies the surface); docs/plan.md:860 (S4, ticked). The export refusal of a spline face has been removed since S4 wrote splines. The rejected options are the author's own, with no source.
