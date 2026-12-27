## PR #292 — 2026-12-15

Task G1, part 3, `Surface::moved`.
- `Surface::moved` is required for the reasons given for `Curve::moved` in #269, with the same alternatives rejected: matching on records, a wrapper shape, a provided default that fails. It returns `Arc<dyn Surface + Send + Sync>`.
  Revisit: as for curves; not cheap to reverse once outside implementors exist (removing or changing the method breaks them).
- `Cylinder` moves its section `Circle` and copies the rest. `Cone`, `Sphere` and `Torus` move their frame only: radii, angles, domains and the stored linear tolerance do not depend on where the surface is, so a normal is undefined at the same parameters before and after. Rejected (author's own): rebuilding through `new`, which re-checks values a move cannot change.
- `Sphere` and `Torus` landed on dev while this was in review; they get `moved` here rather than in a separate PR, because the trait change does not compile without them.
- A `NurbsSurface` moves its control points in index order and keeps knots and weights, as the curve does: exact for a rational surface. The NURBS normal is held to its derived bound under cube rotations, not to the bit, since it normalises a cross product of computed partials.
- P-curves are in the surface's parameters, so a move leaves them as they are; `Curve2` has no `moved`.
- docs/decisions/PR-115.md gains an `Edit` paragraph: G1 kept the `Frame` as the placement, and `RigidTransform::new(frame)` converts one.
Sources: docs/design.md (rigid transforms, tolerance section 3), docs/plan.md G1, crates/geometry/src/surface.rs, #269 and its entry docs/decisions/PR-269.md.
