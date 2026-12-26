# 413. Sweep a square profile along an open smooth path, and refuse a path that turns back

Status: accepted, 2026-12-25.

## Context

P4-30 asks for a profile with holes along an open smooth path, as a solid or a sheet, with edges from the stored surface, and a typed error for what it does not name. P4-17's `sweep` fits one side for each profile loop, and `PathFrames` gives the frames.

## Decision

- `sweep_solid` and `sweep_sheet` take `(profile, path, options, tolerance, ids)` and return a `LayeredBody`, as the other bodies do. The new public types are `SweepBodyOptions`, `SweepPlacement` and `SweepError`, all `#[non_exhaustive]`. `SweepBodyOptions` is `Clone` and not `Copy`, as `LoftBodyOptions` is, so that it can later hold a list. It has no `Default`: the tolerance has none, and neither has the frame rule, since the rotation-minimising default of docs/design.md needs a start direction, and any fixed one is along the tangent of some path. `SweepError` wraps `ConstructError` and adds what belongs to a body.
- `SweepPlacement::InPlace` keeps the profile where it is drawn, relative to the start frame. `InFrame` reads its coordinates in the start frame.
- The profile must be square to the start tangent: a control point the linear tolerance or more out of the plane through the profile's origin is refused (`>=`). For a square profile the frame's x cross y is the tangent, so the volume element of the swept map is |C'| (1 - d.K). The frames' twist drops out, and d.K >= 1 is exactly where a side folds, for every frame rule. A shift along the tangent drops out too, so a profile ahead of or behind the start is accepted.
- Each loop is fitted on its own by `construct::sweep`. Rings are the sides' end curves. The start cap is on the profile's plane, and the end cap on that plane carried by the motion from the start frame to the end frame.
- A path whose ends are less than the linear tolerance apart (`<`) is closed and refused.
- A path that stops and turns back between its breaks is refused as `FrameError::Crease`. Each smooth piece is taken in 256 equal steps; where the end tangents of a span are more than a right angle apart, the span is halved until both halves are no longer than the linear tolerance (`<=`).
- `construct::sweep` also evaluates each span at (3 - sqrt 5)/2 once the three samples meet the tolerance, and splits a span whose error there is more than twice the tolerance.

## Rejected

- A placement that moves the profile's centroid onto the path's start. The author's own.
- A tilted profile with the same fold test. The author's own: the test is not exact for it, so a folded body could be built.
- Extruded or revolved sides where the path is straight or a circle. The author's own; docs/enhancements.md.
- A `Default` for `SweepBodyOptions`. Source: docs/adr/0248-sweep-error-is-measured-at-samples.md, the tolerance has no default.
- `Copy` for `SweepBodyOptions`, as `BooleanOptions` has. Sources: docs/adr/0402-lofted-bodies-take-loft-sections-and-always-face-out.md keeps `LoftBodyOptions` off it, and docs/adr/0384-extrude-with-one-function-for-solids-and-one-for-sheets.md says that it could not be taken back.
- One set of sections for all the loops of a profile, which should keep a thin wall from crossing. Deferred, the author's own and not tried; docs/enhancements.md.
- A new error variant for a turn back. Source: `PathFrames::new` already treats a reversal at a break as a crease (crates/construct/src/path_frames.rs).
- Leaving a turn back to the fit's error. The author's own: with a tolerance near the profile's size a body was built.
- More evenly spaced samples instead of one at an irrational fraction. The author's own: any even spacing can repeat with the path.
- Holding the extra point to the tolerance itself. The author's own: it would refine or refuse sweeps that the three samples accept over a small excess.
- Looking for turns in `PathFrames`. Deferred, the author's own; docs/enhancements.md.
- Changing P4-17's stall rule in this PR. The author's own: it is a change to the surface sweep with its own review, and one existing test pins the section count of a stall.
- Checking that a sheet faces outward. The author's own: a sheet has no inside for `validate_geometry` to look at.

## Consequences

- A swept side is a spline, also on a straight or circular path.
- A body that meets itself away from a bend is not found.
- Each side may be off by the sweep tolerance on its own, so a wall thinner than twice that can come out crossed, and the body passes its checks.
- Away from the origin some plain sweeps are refused, as stalled or as folding, by a fault in `PathFrames::frame_at` that is being fixed in a change of its own.
- The error is still measured at samples, not proved between them, and the fold test looks at the same places only.
- A path that goes out and comes back within one of the 256 steps is missed by the turn test.
- A smooth piece that turns a long way is refused as stalled: a helix in one piece from 3.5 turns, some tight cubics, and some splines of several spans with uneven knots, as before this PR. A helix of 16 turns, which was accepted as a straight pipe, is now refused too. Those helices and single cubics are swept with more knots.
- With a sweep tolerance much coarser than the profile, the solid can be refused as inside out (`SweepError::Invalid`) while the sheet is built.
- Revisit: when springs or threads are wanted in one piece; let `sweep` add more sections before it counts as stalled, in crates/construct/src/sweep.rs, no public change.
- Revisit: when surface intersection is in (phase 5); test the faces against each other in the kernel's sweep build, no public change.
- Revisit: a tilted profile, once there is a fold test for it, or a closed path, once a task asks; turning a refusal into a body breaks nobody.
- Revisit: the names; renaming one is a breaking change.

## Sources

- docs/plan.md, P4-30; docs/design.md, "Sweeps are approximations" and "Sweep frames".
- docs/adr/0248-sweep-error-is-measured-at-samples.md and docs/adr/0261-sweep-refuses-folding-surfaces.md.
- Pappus-Guldin centroid theorem, the volume oracle: https://en.wikipedia.org/wiki/Pappus%27s_centroid_theorem
- crates/kernel/src/sweep.rs, crates/construct/src/sweep.rs, crates/kernel/tests/sweep_boundaries.rs, crates/construct/tests/sweep_between_samples.rs.

(Paragraph to append to docs/adr/0248-sweep-error-is-measured-at-samples.md:)

Edit (2026-12-25): PR #413 adds a check between the samples. Once all three samples of every span meet the tolerance, each span is evaluated once more at (3 - sqrt 5)/2, and one whose error there is more than twice the tolerance is split; `SweepToleranceNotMet::achieved` may then be the error at that point. Before this, a path that repeats with the samples' spacing, such as a helix of 16 turns, was accepted as a straight pipe; it is now refused as stalled (crates/construct/tests/sweep_between_samples.rs). The stall rule above also refuses one-piece helices from 3.5 turns, with or without this check (docs/enhancements.md). Rejected (the author's own): more evenly spaced samples, and holding the extra point to the tolerance itself. The names kept from this entry are now used by the swept bodies.

Edit (2026-12-25): PR #414 lifts two limits named in this file. All loops of a profile are now fitted at one row of sections, by `construct::sweep_loops`, so at each `v` every side is the same affine copy of its edge of the profile and a thin wall does not come out crossed. A smooth piece that turns a long way is now swept, the helix of 16 turns and the tight cubics among them (the Edit of the same PR in docs/adr/0248-sweep-error-is-measured-at-samples.md). The stalls of splines with uneven knots come from `PathFrames::frame_at`, whose fix is a change of its own.

Edit (2026-12-26): PR #PRNUM makes the change to `PathFrames::frame_at` named under Consequences: a frame asked just past a sample is no longer turned by the rounding of a short chord (crates/construct/tests/sweep_rounding.rs).
