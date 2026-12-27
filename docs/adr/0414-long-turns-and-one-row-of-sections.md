# 414. Split spans too coarse to judge before calling a stall, and fit the loops of a profile at one row of sections

Status: accepted, 2026-12-25.

## Context

Two limits were recorded with P4-30. A smooth piece of a path that turns a long way was refused as `Stalled`, with a message that is wrong there: P4-17's rule gives up when the error has not halved within as many additions as there were sections, and that can happen before the sections are dense enough for the error to fall. Each loop of a profile was fitted on its own, so the sides of a thin wall could cross while every check passed.

## Decision

- A worst span is too coarse to judge when the path, going by its curvature at the three samples, turns more than 60 degrees over it (`>`); when the frame at a sample or at its end is turned more than 60 degrees (`>`) from the one at its start; when the path bends toward directions more than 60 degrees apart (`>`) at two of the samples, a bend counting only where curvature times speed squared times the span's length squared over 8 is more than the tolerance (`>`); or when only the check between the samples found the error.
- A sweep keeps P4-17's count and adds a second one, restarted at each worst span that is too coarse. It stalls only when both have run out. So no sweep stalls earlier than before, and a sweep that was built is built with the same sections.
- A tolerance of at most 256 epsilons of the largest coordinate of the first sections (`<=`) is under the rounding of the error, so the first count alone decides.
- `construct::sweep_loops(loops, path, rule, limits, tolerance)` fits all loops of a profile at one row of sections and returns one `Sweep` for each. `sweep` is it for one loop, and `sweep_solid` and `sweep_sheet` use it. At every `v` the sides are then one affine copy of the profile, so a wall cannot cross there.
- No new error or variant.

## Rejected

- A floor of 64 on the stall count. Source: docs/enhancements.md as PR #413 left it. It does not help a piece that already has more sections.
- The turn of the frames alone. The author's own, tried: 64 turns in one piece come back to the same frame at every first sample.
- The turn of the path's tangent and of the frame, without the direction of the bend. The author's own, tried: a steep spiral in rotation-minimising frames, or in a fixed direction across its axis, turns neither and was refused from 3.5 turns.
- A bend counted however slight. The author's own: where a path is all but straight the direction of its curvature is rounding or noise.
- Comparing the direction of the bend at the ends of a span too. The author's own: a section at a break of the path has two curvatures.
- A right angle in place of 60 degrees. The author's own, tried with the frames alone: 10 of 4999 random single cubics were still refused.
- One count restarted at a coarse span, in place of two. The author's own: an error that halves against the first count need not halve against one restarted higher up. A unit test shows it on the counts; no path that does it has been found, so the second count is a precaution.
- Passing all loops to `sweep` as one run of segments, which needs no new name. The author's own: the loft refuses the gap between loops as `SectionNotJoined` (crates/construct/src/loft.rs).
- Refusing a thin wall with a typed error. The author's own: it needs the least distance between loops, and one row of sections removes the cause.
- A default cap on added sections. The author's own: it would change which calls succeed, and `with_max_added_sections` already bounds the work.

## Consequences

- Every helix tried from 0.01 to 40 turns in one piece is swept: 1200 random ones with radius 0.1 to 100 mm, rise 0.001 to 1000 times the radius and all three frame rules, of which the rule of P4-17 refuses 364.
- A long turn costs time quadratic in its sections. In a release build, at radius 10, 40 turns take 0.2 s at 0.1 mm and 7 s at 0.0001 mm, and 4 turns take 9 minutes at 1e-12 mm (12292 sections).
- A tolerance that cannot be met but is above the rounding level is refused only once the sweep has split down to where the error stops falling. This takes seconds to minutes, growing with about the square of the path's length: a rippled line (1e-4 mm, 100 rad/mm) with noise of 1e-6 mm, swept to 1e-7 mm, takes 29 s over 10 mm (3086 sections), 88 s over 20 mm (5166) and 253 s over 30 mm (8629), where over 10 mm it stopped at 14 sections. The figures depend on the noise.
- Some paths once refused as `Stalled` are now refused because the path has no curvature at a parameter (`Frame`).
- A path of very uneven speed, turning or not, can still be refused as `Stalled` (docs/enhancements.md).
- Sides at different `v` can still cross where the sweep folds between samples or comes back beside itself.
- This change does not fix the fault in `PathFrames::frame_at` that can stall splines with uneven knots; that fix is a change of its own.
- Revisit: the 60 degrees, if a real path is still refused; `COARSE_TURN`, `COARSE_TRACE` and `COARSE_COSINE` in crates/construct/src/sweep.rs, no public change.
- Revisit: sweeps that take too long in practice; a default for `max_added_sections` in `SweepLimits::new`, which would change which calls succeed.
- Revisit: the name `sweep_loops`; renaming it after a release is a breaking change.

## Sources

- docs/adr/0248-sweep-error-is-measured-at-samples.md, the stall rule this changes.
- docs/adr/0413-swept-bodies-from-a-profile-and-a-path.md and docs/enhancements.md, the two limits.
- crates/construct/src/sweep.rs; crates/construct/tests/sweep_long_turns.rs, crates/construct/tests/sweep_loops.rs, crates/kernel/tests/sweep_walls.rs.
