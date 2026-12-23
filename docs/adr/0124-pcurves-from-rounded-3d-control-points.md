## PR #124 — 2026-12-13

Task P4-1, second half.
- The p-curve comes from the 3D curve's rounded control points. Rejected: the circle's centre and radius in the plane's axes, a second rounding path that each new shape would repeat; and from `Circle2`, which adds another shape to match.
  Revisit: if a p-curve is needed more exact than the 3D coordinates hold.
- The plane is given by its `Frame`. Rejected: `&Plane`, whose domain must already hold the p-curve, when a planar profile (P4-9) sizes its plane from its p-curves.
  Revisit: if callers pass the wrong frame in practice.
- A control point off the plane by `linear` or more is an error (`<` accepts). Rejected: projecting with no check, which returns a p-curve that breaks `Curve2`'s contract in silence; and measuring the curve itself, a closed form per shape, to accept a band up to `sqrt(2)` times as wide. P4-9 wants a tenth of the tolerance and passes a tighter `Tolerance`.
  Revisit: if an imported tilt is refused wrongly.
- Every constructor that takes a plane returns the curve and its p-curve together; there is no public p-curve helper. Rejected: converting one alone, which leaves the edge's pair 0.016 rad apart. The helper stays `pub(crate)` until P4-9 needs it.
- `nurbs` depends on `numeric` directly, so these constructors take a `Tolerance`. Rejected: a bare `f64` distance, where every neighbouring constructor takes a `Tolerance`.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/124; docs/plan.md:1329-1334 (task P4-1); crates/nurbs/src/analytic.rs:103 `from_line_on_plane` and :121 `from_circle_on_plane` (p-curve from the rounded 3D control points); crates/nurbs/src/analytic.rs:105 and :123 (`frame: &Frame`, not `&Plane`); crates/nurbs/src/analytic.rs:100-101 and :139-140 (`tolerance.linear()`, `<`); crates/nurbs/src/analytic.rs:183 (`NurbsError::NotOnPlane` returned); crates/nurbs/src/error.rs:49 (`NotOnPlane { index, distance }`); crates/nurbs/Cargo.toml:11 (`numeric` as a normal dependency, for `Tolerance`). The rejected options are the author's own, with no source.
