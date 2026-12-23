## PR #166 — 2026-12-13

Task G5, part 1, `Cone::new`. The cone records constructor inputs, so a record rebuilds it with the same checks.
- `v` is the distance along the axis, as the plan says. Rejected: the distance along the surface, which makes a circle's height `v cos a`.
- Three half-angle errors: `InvalidHalfAngle`, `ConeIsCylinder`, `ConeIsPlane`. Rejected: one `DegenerateCone`, which hides what to build; returning a `Cylinder`.
- A domain may start past the apex by at most the linear tolerance, measured along the surface. Rejected: refusing any negative start radius, which refuses an apex found by `-R / tan`; comparing the radius, which at a half-angle of 1e-6 rad lets a face run 10 mm past the apex.
- The shortest domain is measured along the surface (`height / cos a`). Rejected: the height, which refuses a ring 2 mm wide at 1e-6 rad from a plane.
- The radius at `v = 0` may be zero. Rejected: `Cylinder`'s "radius above the tolerance", which would force a cone from its apex to start just above 0.
- A domain whose largest radius is `<= linear` is `ExtentBelowTolerance`, since the normal is undefined on all of it. Rejected: accepting a face with no normal anywhere.
- One side of the apex, widening with `v`, and no negative half-angle; reverse the frame to narrow upwards. Rejected: a signed half-angle, two spellings of one surface.
- Each shape names its own domain error (`PastApex` here; G6 and G7 add theirs). Rejected: one shared variant whose number would be a radius, a latitude or a distance depending on the shape.
  Revisit: if G6 and G7 find a shared domain error reads better; replace `PastApex` in crates/geometry/src/error.rs, a breaking change to `GeometryError`.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/166; docs/plan.md:988 (G5, v runs along the axis, one side of the apex; refused by name at :989-991); docs/design.md:399 (a cone stops at its apex) and :418 (a cone apex collapses the boundary, normal undefined); crates/geometry/src/cone.rs:85 (Cone::new), :97-103 (the three half-angle errors), :110 (extent along the surface, / cos), :117-118 (PastApex), :122 (r1 <= linear, ExtentBelowTolerance); crates/geometry/src/error.rs:42-52 (the four new variants); crates/geometry/src/circle.rs:40 (radius extent check Cylinder shares). The rejected DegenerateCone, returning a Cylinder, refusing any negative radius, comparing the radius, the signed half-angle and the shared domain error are the author's own, no source.
