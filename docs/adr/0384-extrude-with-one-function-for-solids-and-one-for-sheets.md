# 384. Extrude with one function for solids and one for sheets

Status: accepted, 2026-12-24.

## Context

P4-22 pushes a planar `Profile` without holes along a vector and returns a body with its change report. The surfaces come from `construct` and the body from `build_layered`. PR 350 left it to this task whether the finished body is checked. This is the whole task.

## Decision

- **Two functions, `extrude_solid` and `extrude_sheet`.** Both take the profile, the vector, the tolerance and the ID source, and return a `LayeredBody`. A taper or a second direction comes later as a function beside these two, as `loft_with_ends` is beside `loft`.
- **The start cap is always the one on the profile's plane**, and the report follows the profile, whichever way the vector points. For a vector against the profile's normal the stack is built inside out and turned with `Body::invert`, which keeps every ID.
- **The report's request index is the position in `profile.outer().edges()`.** `profile.outer().sources()` gives the caller's curve. P4-23 counts the edges of holes on after those of the outer loop, hole by hole in the order of `profile.holes()`, with the same roles, so no number given today changes.
- **A circle whose side is a spline gets spline edges and spline p-curves on the caps too**, all from `NurbsCurve::from_circle_on_plane`, so every p-curve is exact. design.md keeps the circle on an edge between an analytic face and a spline one, and fits the p-curve. Here the other face is a plane, which takes any p-curve exactly, and the plan does the same in P4-26.
- **A `Cylinder` that would be off by the linear tolerance or more (`>=`)**, because the vector is not quite along the axis, **is replaced by the exact spline.** With the default tolerance that takes a push of more than 1 km. A spline side stops at `nurbs::MAX_KNOT`, so above about 1.049 km such a push is refused.
- **An angle to the plane of less than the angular tolerance (`<`) is `DirectionInProfilePlane`, and caps less than the linear tolerance apart (`<`), measured square to them, are `ExtentBelowTolerance`.** Equal is accepted for both.
- **The finished body is checked with `validate_geometry`, and a fault is `ExtrudeError::Invalid`.** The check catches a profile made with a looser tolerance, and a gap in the profile that adds to a cylinder's error. `Invalid` has a named field, so that the edge of the profile can be added later.
- **`build_layered` gets no checked variant.** PR 350 left that open until this task calls it. The extrusion runs the check itself, once the body is turned the right way out.
- **`ExtrudeError` is not `Copy`**, so that a variant can later hold a list.
- **A profile with holes is a named error** until P4-23.
- **The caps are the profile's plane, widened past the outer loop by the linear tolerance**, as `revolve_line` does for its flat sides.

## Rejected

Apart from the caller's index, the fitted p-curve and the checked variant of `build_layered`, which have a source below, these are the author's own.

- One function that takes a `BodyKind`. That enum can gain kinds that an extrusion cannot make, and would then need an error for them.
- Exchanging the two ends for a vector against the normal. It moves `StartCap` to the far end when a user turns the direction round.
- Reversing the loop for such a vector. It changes every index and curve.
- The index of the caller's curve in the report, as the phase 6 draft suggests for a curve split at a crease. The vertex at the crease would then have the role and index of the curve's own start.
- Keeping the `Circle` and fitting its p-curve on the side, which is design.md's rule read literally.
- Storing a cylinder's error as the edges' tolerance. It loosens a body that has an exact form, and stops at the growth limit.
- Refusing every push whose cylinder would be off. Up to `nurbs::MAX_KNOT` there is an exact form.
- A limit on the vector's length. A long vector close to the plane would pass.
- Leaving the check to the caller, who would have to know that it can fail.
- A checked variant of `build_layered`, which PR 350 names. It would check a body pushed against the normal before `invert`, not the finished one.
- A tuple variant for `Invalid`, which cannot gain a field without breaking callers.
- A `Copy` error, as `LayeredError` is. It could not be taken back.
- Extruding the outer loop alone when there are holes. It gives the wrong solid without saying so.
- Caps with the exact box of the loop. Rounding puts a spline's p-curve outside the domain.

## Consequences

- A curved side, a circle's included, is refused for a push at a very low angle, though the caps are far enough apart: when its control points, seen along the push, are all less than the linear tolerance from the line through the first control point and the one farthest from it. A straight spline is refused too, if the push is almost along it. A side made from a `Line` has no such limit, so a profile of lines can give a solid thinner than the tolerance. docs/enhancements.md has all three.

Revisit: if the names or the split into two functions do not suit callers; rename or merge them in crates/kernel/src/extrude.rs. Cheap until a release carries them, and a breaking change after.

Revisit: if the start cap should follow the direction instead; exchange the ends in `Push::finish`. Not cheap once something is bound to the roles.

Revisit: when the feature tree turns an index into a label; change the numbering in `Push::rings_and_sides`. Not cheap after a release.

Revisit: if the spline that replaces a cylinder is unwanted; change one condition in `Push::sweep`. Cheap.

Revisit: if the check's time shows on large profiles; add a variant without it. Cheap.

Revisit: if other callers of `build_layered` repeat the same check; add the checked variant beside it. Cheap.

## Sources

Lines as of [8b2fdd0](https://github.com/oakprow-labs/rcad-kernel/tree/8b2fdd020e47f185245e6788ba55a50b16d0ea03), the commit this branch started from.

- [docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/8b2fdd020e47f185245e6788ba55a50b16d0ea03/docs/plan.md?plain=1#L1461-L1505): 1461-1469 (P4-22), 1471-1478 (P4-23) and 1501-1505 (P4-26, spline circles next to a plane).
- [docs/design.md](https://github.com/oakprow-labs/rcad-kernel/blob/8b2fdd020e47f185245e6788ba55a50b16d0ea03/docs/design.md?plain=1#L520-L534): 213-223 (one change report), 520-534 (exact where the type exists; an edge between an analytic and a spline face) and 862-863 (`kernel` is over `construct`).
- [docs/drafts/phase-6.md](https://github.com/oakprow-labs/rcad-kernel/blob/8b2fdd020e47f185245e6788ba55a50b16d0ea03/docs/drafts/phase-6.md?plain=1#L432): 432 (one index for the pieces of a creased curve).
- Earlier decisions: [PR 350](0350-one-builder-for-layered-bodies.md) (the check, and a checked variant, left to P4-22; roles and indices), [PR 356](0356-layered-sheets-by-second-constructor.md) (`invert` keeps a report true), [PR 152](0152-one-extrusion-per-profile-type.md) and [PR 153](0153-circle-pushed-near-its-axis-is-a-cylinder.md) (the kind of an extruded surface, and `deviation`), [PR 183](0183-planar-profile-limit-tenth-of-tolerance.md) (the planarity limit).
- Code: crates/construct/src/extrude.rs:130 (`deviation`), crates/construct/src/revolve.rs:370-384 (the widened plane), crates/construct/src/loft_ends.rs:192 (`loft_with_ends`), crates/nurbs/src/analytic.rs:121 (`from_circle_on_plane`), crates/nurbs/src/knots.rs:17 (`MAX_KNOT`), crates/topology/src/invert.rs:47 (`invert`), crates/numeric/src/tolerance.rs:83 (the growth limit).
- Tests: crates/kernel/tests/extrude.rs and extrude_boundaries.rs.
- No other kernel's code was read.
