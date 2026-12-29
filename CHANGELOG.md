# Changelog

What landed on `gpullela/dev`, newest first: one line per merged PR, written
once per release from the merged PRs. The reasons behind a change, what was
rejected and what would reverse it, are in the file in `docs/adr/` that starts
with the same PR number (earlier entries too). Breaking changes are marked
**Breaking**.

PRs into `gpullela/dev` do not touch this file: the release's docs PR writes it.
Earlier history is in `docs/adr/` and the git log.

## Unreleased

## Release 9, patch 1 — 2026-12-29

Version 0.9.1. The code of the crates is that of 0.9.0. The README on each
package page now says that the crates are released.

- #485 — sync of `main` (release 9, #483) back into `gpullela/dev`.
- #484 — later versions are published by a workflow with trusted publishing, after a dry run and the owner's approval; `SECURITY.md` says which versions are supported.

## Release 9 — 2026-12-28

Version 0.9.0.

- **Breaking** (#477): the nine crates are renamed `rcad-<crate>`, and code writes `rcad_kernel`, `rcad_geometry` and so on where it wrote `kernel`, `geometry`. The folders keep their names. The nine are set so that they may be published; nothing is published.
- **Breaking** (#465): the boolean of two solids is public: `rcad_kernel::boolean`, with `BooleanRole` and `BooleanResult::report`. `BooleanOptions` is no longer `Copy`. `BooleanFault` gains `UnsupportedPair` and `Unsolved`, and `InvalidOperandCause` gains `UnrelatedIdSources`.
- **Breaking** (#440, #444): `construct::RevolvedSurface` gains `Cone`, `Sphere` and `Torus` and is now `#[non_exhaustive]`, so a `match` on it outside `construct` needs a `_` arm. A slanted line revolves into a `Cone` and an arc into a `Sphere` or a `Torus`, where both gave a spline surface; `revolve_circle` now refuses some arcs that it accepted, as `TorusReachesAxis`. `revolve_solid` builds both, also next to a spline side.
- **Breaking** (#437): `SurfaceRecord` gains `Sphere`, so a `match` that lists every variant needs one more arm, and a body on a sphere is now saved.
- **Behaviour change** (#439): `loft_solid` refuses a side that passes through a flat cap, with the new `LoftError::CrossesCap` or `CapUndecided`.
- **Behaviour change** (#460): `Body::validate`, and so `validate_geometry`, also judges the winding of a loop whose collapsed-side marker is a circle, ellipse or spline, so a badly wound body that passed is refused.
- **Behaviour change** (#461, #467): area and volume cut spline p-curves at every surface break and close loops that are open in (u, v), so some values change. `fit_pcurve` and `pcurve_error_bound` now take cones, spheres and tori, which were `UnsupportedSurface`; `fit_pcurve` needs no map on them.
- **Behaviour change** (#424): path frames keep their direction where the step to them has none, so some frames of `PathFrames` differ from before.
- **Behaviour change** (#418, #438, #441): `intersect_surfaces` answers pairs of cylinders that it refused, and gives the new `IntersectError::SingularIntersection` where two whose axes are not parallel touch, or nearly do.
- #482 — fix: each published package carries `NOTICE`, the README's links work from a package page, and `rcad-topology` leaves out the `make_bodies` example, which did not build there.
- #480 — sync of `main` (the nightly file, #479) back into `gpullela/dev`.
- #478 — M1: `topology`'s area and volume and the independent measure are compared on boolean results; M1 is ticked.
- #476 — the nightly's mutation checks run in sixteen jobs.
- #475 — the progress pages count the public boolean as partial.
- #474 — the limits that a stress test of the boolean found are written down, with one new test; P5-18 is ticked.
- #473 — the search for crossing loops is nearly linear.
- #472 — fix: oblique cuts of a cylinder that were refused at special angles.
- #471 — the test suite takes about an eighth less CPU time, with the same results.
- #470 — the nightly mutation checks build three more crates optimised.
- #468 — P5-35: tests of random pairs and chains of booleans; fix: `NurbsCurve::nearest_point` could return `Overflow` on a very short open curve.
- #467 — the area and volume of loops that are open in (u, v) (see above).
- #466 — evaluation and p-curve fitting are faster, with the same results.
- #464 — the nightly's ten rounds have two hours, and its mutation checks more jobs.
- #463 — P5-34: two cylinders are tested through the whole boolean, and two refusals are fixed.
- #462 — B7: the usage guide shows a one-sided sheet; B7 is ticked.
- #459 — P5-33: booleans of a box and a cylinder are tested end to end.
- #458 — P5-32: booleans of boxes are tested end to end.
- #457 — the progress page shows phase 5.
- #456 — P5-30: a boolean's result is checked before it is returned.
- #455 — `helm@tiphyslabs.com` is the contact address.
- #454 — P5-29, part 2: a boolean's result tells where each entity is from.
- #453 — the Best Practices badge, and how to report bugs.
- #452 — P5-29, part 1: the faces a boolean keeps are sewn into one body.
- #451 — sync of `main` (Release 8, #450) back into `gpullela/dev`; no code change.
- #449 — P4-32: a body from every operation is saved, loaded and compared.
- #448 — P5-6a: tests and docs of what happens to parent records.
- #447 — P5-28, part 2: which groups of faces a boolean keeps.
- #446 — P5-28, part 1: the groups of faces of a split operand.
- #445 — P5-26: faces are split along closed curves, and holes are placed.
- #444 — P4-27, part 2: arcs revolve into spheres and tori (see above).
- #443 — P5-25, part 2: faces with holes are split along the chains that touch them.
- #442 — P5-25, part 1: faces are split along open chains.
- #441 — P5-15, part 2: two cylinders meet in one closed curve.
- #440 — P4-27, part 1: a slanted line revolves into a cone (see above).
- #438 — P5-15, part 1: two cylinders where one passes right through the other.
- #437 — G6: a sphere is saved in records (see above).
- #436 — P4-26a: `revolve_solid` builds a spline side next to a cylinder.
- #435 — P4-26: `revolve_solid` turns spline sides in part turns and rings.
- #434 — the nightly's mutation checks run in six jobs.
- #433 — P4-33: tests of the validation case and the hard inputs.
- #432 — P5-23: the new arcs of a boolean.
- #430 — the nightly report finds or creates its own issue.
- #429 — P5-24: the edges of a boolean's operands are split at the new vertices.
- #428 — the working rules in `CLAUDE.md` are brought up to date.
- #426 — P5-36, part 1: new `intersect::intersect_curve_curve`, for lines, circles and ellipses of one plane or cylinder; new `IntersectError::CurveNotOnSurface`.
- #424 — path frames just past a sample (see above).
- #420 — the workflow that never closed an outside pull request is removed.
- #419 — a workflow for a new crate's first publish to crates.io, run by hand.
- #418 — P5-14: the cylinder pairs that have a closed form.

## Release 8 — 2026-12-26

Version 0.8.0.

- **Breaking** (#415): rcad-kernel is now licensed under AGPL-3.0-only; earlier commits and releases keep the licence they were published under. The crates name it with `license = "AGPL-3.0-only"` in place of `license-file`.
- **Breaking** (#382): `FitError` is now `#[non_exhaustive]`, so a `match` on it outside `fit` needs a `_` arm; new `fit::pcurve_error_bound` bounds the 3D error of a p-curve.
- **Behaviour change** (#397): `Body::validate_geometry` refuses a solid that is inside out, or whose volume cannot be told from zero, with the new `GeometricError::ShellInsideOut` and `ShellUndecided`; new `Body::signed_shell_volume`.
- **Behaviour change** (#413, #414): `construct::sweep` checks each span at one more place, so it splits more or refuses some paths; it now sweeps long spirals that stalled before.
- **Behaviour change** (#390): `least_squares_surface` and `approximate_surface` end a surface exactly at a grid side that is one point.
- **Behaviour change** (#375): `intersect_curve_surface` lets an end of a curve stand for a crossing only if it is on the patch, which changes some answers.
- **Behaviour change** (#376, #379, #383): `intersect_curve_surface` now answers for splines with a plane or a cylinder, which was `UnsupportedCurve`; new `IntersectError::BudgetExceeded`.
- **Behaviour change** (#373, #377, #378): `face_area`, `face_volume` and the shell and body measures now split p-curves at every surface break they meet, so some wrong values returned as `Ok` are now right.
- **Behaviour change** (#403, #410): `locate_in_face` places a point against a curved p-curve itself, and no longer returns `AmbiguousNearest` for a point with two places of an elliptic edge as near.
- **Behaviour change** (#411): fix: `Ellipse::nearest_point` could return a far point when the query was a rounding error below angle 0.
- #427 — the nightly mutation checks also build the test support crate `test-bodies` optimised.
- #425 — a test process of the nightly mutation checks may use at most 1.5 GiB of memory, so that a mutant that allocates without end cannot take the runner down.
- #422 — the nightly mutation checks build the lower crates optimised and share the mutants evenly, so that they are more likely to end in time.
- #421 — `.github/CODEOWNERS` has lines of its own for the workflows and for itself.
- #417 — P5-13, part 2: `intersect_surfaces` cuts a leaning plane with a cylinder in a circle or an ellipse.
- #416 — P5-13, part 1: new `intersect::intersect_surfaces` for two planes, and a plane along a cylinder's axis; new `IntersectError::ToleranceNotMet`.
- #414 — new `construct::sweep_loops` fits all loops of a profile at one row of sections.
- #413 — P4-30: new `kernel::sweep_solid` and `sweep_sheet`, with `SweepBodyOptions`, `SweepPlacement` and `SweepError`.
- #412 — test support: the measuring oracle no longer gives wrong answers or times out on the cases found.
- #410 — P5-22, part 2: new vertices where edges meet faces, used inside `kernel` only.
- #409 — P4-29, part 2: a loft may start at a point, or have a point at each end.
- #408 — P4-29, part 1: sharp loft sections, and a point as the last section.
- #407 — P4-26, part 1: `revolve_solid` turns spline sides all the way, with poles on the axis.
- #406 — P5-12: p-curves of an intersection curve, used inside `intersect` only.
- #405 — P5-22, part 1: joining the points of a boolean's new vertices, inside `kernel` only.
- #404 — tests get a margin from the last bit of the maths library; `docs/design.md` says each shell of a solid has a positive volume.
- #403 — P5-27: whether a point is in a solid, inside `kernel` only.
- #402 — P4-28: new `kernel::loft_solid` and `loft_sheet`, with `LoftBodyOptions` and `LoftError`; `LoftSection::segments` and `is_sharp`.
- #401 — S7: `fit_pcurve` needs no map on a plane or a cylinder.
- #400 — P4-25: `revolve_solid` turns a profile clear of the axis all the way, into a ring.
- #399 — the right answers for the hard surface cases of the fitting corpus are restated; tests and docs.
- #398 — the nightly run repeats the test suite ten times, and the merge queue saves no build caches.
- #396 — the right answers for the hard curve cases of the fitting corpus are restated; tests and docs.
- #395 — P4-23: extrude profiles with holes.
- #394 — the merge queue skips tests that the pull request already passed on the same files.
- #393 — S7: a fitted p-curve is held inside its surface's domain.
- #392 — S7: new `fit::fit_pcurve`, with `PcurveLimits` and `PcurveFit`.
- #391 — tests of the flat-side limit of extrusions and of a knot's second span; a note that operations use one thread.
- #389 — new `fit::interpolate_curve_local` and `interpolate_curve_local_2d`, curves that stay close to the lines between their points.
- #388 — CI: the Windows tests run in three jobs.
- #386 — P4-24, part 2: revolve profiles with an edge on the axis, part of a turn or all of it.
- #385 — P4-24, part 1: new `kernel::revolve_solid` and `RevolveError`, for part turns.
- #384 — P4-22: new `kernel::extrude_solid` and `extrude_sheet`, with `ExtrudeError`.
- #381 — new `NurbsSurface::derivative_bounds`.
- #380 — new `NurbsCurve::derivative_bounds` and `NurbsCurve2::derivative_bounds`.
- #374 — OpenSSF Scorecard runs weekly on `main`, without publishing.
- #372 — the decisions files move to `docs/adr/` with plain names.
- #371 — three test gaps from release 7 are closed, and two timing tests are steadier.
- #370 — sync of `main` (Release 7, #369) back into `gpullela/dev`; no code change.
- #367 — CI: the macOS jobs run only for changes going into `main`.

## Release 7 — 2026-12-23

Version 0.7.0.

- **Breaking** (#361, after #347): the licence changes. rcad is now source available under the PolyForm Shield License 1.0.0 (`LICENSE`, with a `Required Notice:` line in `NOTICE`): you may use, change and share it for any purpose except to provide a product that competes with rcad, or with a product the licensor or its affiliates provide using it; the licence text decides. Earlier commits and releases keep the licence they were published under. The crates name the file (`license-file`) in place of `license = "Apache-2.0"`.
- **Breaking** (#362): `HalfEdgeRecord` gains `collapsed_side`, so code that builds one with a struct literal must add it. JSON without a marker is byte for byte as before and older JSON loads; an older build reading a body with a marker drops the marker without saying so.
- **Behaviour change** (#358, #359): `Body::validate_geometry` is stricter: a collapsed side with no marker where the surface has no normal, a marker the wrong way round, or a marker whose path leaves its vertex or the surface's domain is now a fault.
- #368 — tests: the two volume tests that look for the smallest target met take a few volume computations instead of about 50, so the nightly's baseline stays under its time limit.
- #366 — fix: `NurbsSurface::nearest_point` could return a far point, or `Overflow`, for a point on a curved spline surface at a knot line, so `locate_in_face` could place a point inside such a face `Outside`. Found by this release's freeze checks; older than this release.
- #365 — fix: `locate_in_face` could place a point on the wrong side of a face when it was level, along `u`, with a corner where two p-curves do not meet exactly (a point one radius outside a half cylinder's cap was `Inside`). Whole cylinder caps and faces with a round hole had it too. A face with a side collapsed at constant `u` no longer reports its inside points as `Outside`. Found by this release's freeze checks; the fault is in 0.6.0 as well.
- #364 — this release's version, changelog, `docs/STATUS.md` and README, and the licence wording of `docs/design.md` and of the header comment of `deny.toml`.
- #363 — P4-21, last part: `build_layered` takes rings of one closed edge and of two edges; `LayeredError::TooFewSegments` is now only for a start ring with no points.
- #362 — P4-19, part 3: a body with a collapsed-side marker saves and loads, with new `CollapsedSideRecord` and `HalfEdgeRecord::collapsed_side`. A body on an analytic `Sphere` still cannot be saved.
- #361 — the licence is PolyForm Shield 1.0.0 (above).
- #360 — fix: `face_area` and `face_volume`, and the shell and body measures, read collapsed-side markers; a flat triangle collapsed at constant `u` measured 0 with an error of 0.
- #359 — P4-19, part 2: `validate_geometry` checks that the surface stays at the vertex along a marker's path; new `MisfitKind::CollapsedSideOffVertex`.
- #358 — P4-19, part 1: `validate()` and `validate_geometry()` follow the marker of a collapsed side; a whole sphere or a half ball with its markers now passes `validate()`.
- #357 — P4-21, part 2: `LayeredGeometry::with_layer`, a capped solid of several layers.
- #356 — P4-21, part 3: `LayeredGeometry::sheet`, a body of layers without caps.
- #355 — P4-18, last part: the Euler operators that would lose or misplace a marker fail with the new `TopologyError::CornerHasMarker`, and `invert` moves markers.
- #354 — P5-21: which faces of two bodies can meet (planes and cylinders), used inside `kernel` only; no public API change.
- #353 — P5-16, part 2: `intersect_curve_surface` answers for a circle or an ellipse with a cylinder, which was `UnsupportedCurve`; no new public name.
- #352 — P5-31: a save and load round trip as a test helper; tests only.
- #351 — P4-18, first part: `CollapsedSideMarker` on a halfedge, with `HalfEdge::collapsed_side`, `Body::set_collapsed_side` and `Body::remove_collapsed_side`.
- #350 — P4-21, part 1: `kernel::build_layered` builds a capped solid of one layer with its change report, with `LayeredGeometry`, `LayeredRing`, `LayeredSides`, `LayeredSurface`, `LayeredBody`, `LayeredRole`, `LayeredPart` and `LayeredError`.
- #349 — a workflow meant to close pull requests from outside the organisation: outside contributions are not open yet, as `CONTRIBUTING.md` says. GitHub blocks its trigger, `pull_request_target`, on public repositories by default, so it does not run yet.
- #348 — crate metadata (description, keywords, categories, readme, repository); nothing is published.
- #347 — the licence became Apache 2.0 with Anti-Hypocrite Exclusion; replaced by #361 before any release carried it.
- #346 — sync of `main` (Release 6, #344) back into `gpullela/dev`; no code change.
- #345 — nightly 2026-12-20, carrying #343: the Oakprow and Tiphys Labs attribution, `TRADEMARKS.md` and the tagline; docs only.

## Release 6 — 2026-12-20

- #341 — nightly 2026-12-19, the night's one integration PR into `gpullela/dev`, carrying #333 to #340. P5-19 (#333): `kernel::check_operands(first, second, options)` checks the preconditions of a boolean (solids, validity and geometric validity at the tolerance, the growth limit, shared IDs, the model's size, the guard band) and hands both bodies back in the `BooleanError`; `numeric::within_or_at`, and `Tolerance::DYNAMIC_RANGE`, `GUARD_BAND`, `max_extent` and `guard_band`. P5-20 (#334): the hard-case corpus of a boolean (`crates/kernel/tests/hard_cases.rs`), tests only. P5-4, second half (#336, #338, #339): `nearest_point` on `Cone`, `Sphere`, `Torus`, `NurbsCurve` and `NurbsSurface`, with `CurveNearest::new` and `SurfaceNearest::new` so that `nurbs` can build the non-exhaustive results. P5-18 (#335, #337, #340): `kernel::locate_in_face`, `PointInFace` (`Inside`, `Outside`, `OnEdge`, `OnVertex`) and `LocateError` (non-exhaustive, with `UnsupportedSurface` and `UnsupportedCurve` whose Display text names the spline), for faces on a plane, cylinder, cone, sphere, torus or spline surface; `kernel` now depends on `geometry` and `nurbs`; its box in plan.md stays open. Provisional until GP approves: every new public name above. Two tests in `crates/kernel/tests/locate.rs` changed their setup, not their expected value (docs/test-changes.md).
- #332 — sync of `main` (Release 5, #331) back into `gpullela/dev`; no code change.

## Release 5 — 2026-12-19

- #329 — comments only: the remaining mentions of the removed file format are dropped from comments; no code change.
- #328 — STEP support has been removed and is not on the current roadmap: the `step` crate, its tests and its workflow jobs are gone (**Breaking**: the crate and its public API no longer exist).
- #327 — nightly 2026-12-17, the night's one integration PR into `gpullela/dev`, carrying #326: `Body::parents(Entity)` and `Body::set_parents(Entity, &[StableId])` give each entity a list of the stable IDs it came from, saved as `BodyRecord::parents` (a record format change, left out of JSON when empty); new `Fault::SelfParent` from `validate_structure` for an entity that names itself (P5-6a). Provisional until GP approves.
- #325 — G8 part 2: a cylinder face's loops are placed with `geometry::place_loops` and the old copy of the walk is deleted (the code was removed in #328); no public name changes.
- #324 — P5-16 part 1b: `intersect_curve_surface` now also finds where a circle or an ellipse meets a plane; no new public name. A circle or an ellipse with a cylinder stays `IntersectError::UnsupportedCurve`.
- #323 — G8 part 1b: `place_loops` also places a sphere's `u` and a torus's `u` and `v`; no new public name.
- #322 — P5-16 part 1a: `intersect::intersect_curve_surface` for a line with a plane or a cylinder, with `CurveSurfaceIntersection` (`Empty`, `Points`, `LiesIn`), `CurveSurfacePoint` and `IntersectError` (`UnsupportedCurve`, `UnsupportedSurface`, `Geometry`), all `#[non_exhaustive]`; `intersect` now depends on `numeric`. Provisional until GP approves.
- #321 — G8 part 1a: `geometry::place_loops` places the `u` of a face's loops round a cylinder or a cone, with `LoopPcurve`, `SeamError`, `FaceExtent` and the module `seam`. Provisional names.
- #320 — the README progress map is drawn as a squarified treemap with a score badge; no code change.
- #319 — a README status section, `docs/PROGRESS.md` and a generated, checked progress map; no code change.
- #318 — CI: the `dev gate` and `main gate` required checks, and a nightly run whose `nightly-good-*` tag gates PRs into `main`; no code change.
- #315 — P5-11 part 1: the result types of intersecting two surfaces in `intersect`: `SurfaceIntersection` (`Empty`, `Coincident { facing, deviation }`, `Found { curves, points }`), `IntersectionCurve`, `IntersectionPoint`, `PointKind`, `Contact` and `Facing`. Provisional until GP approves.
- #312 — P5-2: the boolean contract in `kernel`: `Operation` (`Union`, `Intersection`, `Subtraction`), `Operand`, `BooleanOptions` (`Default`, `tolerance`, `with_tolerance`), `BooleanResult` (`body`, `into_body`), `BooleanError { fault, operands }`, `BooleanFault` and `InvalidOperandCause`, all `#[non_exhaustive]`; the empty `intersect` crate joins the workspace and `kernel` depends on `numeric`. Provisional until GP approves.
- #313 — P5-6: `Body::copy_from`, `Body::copy_from_with_new_ids` (returning the opaque `IdMap`), `Body::duplicate` and `Body::renew_id`. Provisional until GP approves.
- #311 — P5-3: `Curve::restricted` and `Curve2::restricted`, the part of a curve over a smaller `ParameterRange`, on lines, circles, ellipses and NURBS curves. Provisional until GP approves.
- #310 — P5-7 part 3: seeded random sequences of `sew_edges` and `cut_edge` (`crates/topology/tests/sew_cut_seeded.rs`); tests only; P5-7 ticked.
- #309 — P5-7 part 2b: tests only: round trips of sewing and cutting, and sewing whole shapes.
- #308 — P5-7 part 2: `Body::cut_edge(keep)` cuts an edge in two along its length and is the inverse of `sew_edges`.
- #307 — P5-7 part 1: `Body::sew_edges(keep, gone, survivors, pcurve)` sews two free halfedges into one edge.
- #306 — P5-10 part 2b: `test_bodies::placements`, seeded placement generators with a SplitMix64 `Rng`; test-support only, not kernel API; P5-10 ticked.
- #305 — P5-10 part 2a: `test_bodies::membership`, a membership oracle that classifies points against a block or a cylinder; test-support only.
- #304 — P5-10 part 1: `test_bodies::cells`, a cell oracle for booleans of boxes on a grid; test-support only.
- #303 — P5-1 decision: the result body is sewn, not counted (the trial's second half, with the through hole); tests and decisions only.
- #302 — P5-1 trial, first half: the three flat cases written out by hand, both by sewing and by counting; tests only.
- #301 — P5-5: `Body::split_edge_make_vertex` and `Body::join_edges_kill_vertex`; both halves of a split are new edges with new IDs. Provisional until GP approves.
- #300 — G2: `Body::transform` moves a whole body by a rigid transform; a coordinate at `1e11` times the linear tolerance is refused.
- #299 — G4 part 4b: the torus rows of `closed_form_pcurve`; no new public name.
- #298 — G4 part 4a: the sphere rows of `closed_form_pcurve` (circles of latitude and meridians); no new public name.
- #297 — an enhancement entry only: the loop check's corner test has no room for rounding; no code change.
- #293 — the check of the surface at a p-curve in `Body::validate_geometry` allows for rounding.
- #296 — G4 part 3: the cone rows of `closed_form_pcurve`; no new public name.
- #292 — G1 part 3: `Surface::moved`, a required trait method that moves a surface by a rigid transform.
- #294 — G4 part 2: line and circle p-curves on planes and cylinders come from `geometry::closed_form_pcurve` (the caller was removed in #328); no public name changes.
- #295 — S3 part b: `Body::validate_geometry` checks that the p-curves of each loop meet at the corners.
- #290 — T3 part 1: a measured gap is stored per vertex and edge, and `None` when it is within the kernel's `1e-5` (the code was removed in #328).
- #291 — S3 part a: `Body::validate_geometry` checks that edges, p-curves and vertices agree geometrically, by sampling.
- #289 — docs only: source links added to the decisions entries of PRs 148 to 281.
- #288 — docs only: the sources of 41 decisions entries corrected, appended as `Edit` paragraphs.
- #287 — docs only: source links added to the decisions entries of PRs 3 to 147.
- #286 — tests only: the inverted body's whole-target rule is tested at its own summed error by a float-neighbour search.
- #270 — T2: checking with mixed tolerances: a stored tolerance may be at most `Tolerance::GROWTH_LIMIT` times the linear tolerance, and coincidence is judged at the larger tolerance.
- #269 — G1 part 2: `Curve::moved`, a required trait method, on lines, circles, ellipses and NURBS curves.
- #285 — M1b: a shell or body measures to its target when the faces' summed error is `<=` the whole target; the `ErrorNotReached` payload is then always above the target.
- #284 — CI: a reduced run on pushes to bot branches; no code change.
- #283 — M1a: the test bodies' straight edges take their nominal length as domain so loops close in (u, v) far from the origin; test-support only.
- #282 — the workspace is numbered `0.4.0`, matching Release 4; release N is `0.N.0`.
- #281 — `SECURITY.md` points non-security bugs to public issues; docs only.
- #278 — `main` merged back into `gpullela/dev` after Release 4; no change in content.

## Release 4 — 2026-12-15

- #274 — tests only: an over-long knot multiplicity in a STEP spline is refused by its own check (`import_spline_curves.rs`); two sweep checks at an exact tie are recorded in `docs/enhancements.md`.
- #272 — freeze fix, tests only: both edges of the largest weight `NurbsCurve2::chord_area` accepts are pinned; its doc comment now gives the range the code accepts, `[2^-973, 2^968)` (it said `2^-970` to `2^970`).
- #271 — freeze fix: when a shell or body misses its error target, `MeasureError::ErrorNotReached` now carries the sum of every face's best measure instead of one face's, and a face's best measure is the one of smallest error, not the last tried. **Behaviour change** in the error payload only; a body still fails when any face misses its equal share of the target, even if the summed error meets the whole target (see `docs/enhancements.md`).
- #268 — S5 part one (**experimental**, as #259): `step` reads `B_SPLINE_CURVE_WITH_KNOTS` (and the rational combined instance) as edge curves on planes; `NurbsCurve::pcurve_on_plane` is now public; `step` depends on `nurbs` (in the workspace). A clamped closed spline with its vertex inside is refused as `Unsupported` (task S5 stays open).
- #267 — `docs/plan.md` (protected, at GP's request): S8 unticked, S8a and S8b ticked; no code.
- #266 — S8b: `validate()` judges loops with spline p-curves; new `NurbsCurve2::chord_area`. **Behaviour change:** bodies whose spline loops were skipped can now fail with `Fault::LoopTooThin`; a spline whose area cannot be computed counts as too thin. `nurbs` is now a regular dependency of `topology` (in the workspace). One existing test now expects `LoopTooThin`.
- #265 — tests only: 8 loft end and neighbour tests salvaged from `aws/loft-end-neighbour`, in `crates/construct/tests/loft_neighbour_ported.rs`.
- #264 — P5-9: `test_bodies::measure` (`face_integral`, `area`, `volume`, `solid_angle`, `solid_angle_within`, `contains`, `BUDGET`, `OracleError`) in the test-support crate; an independent measure of a body for checking booleans. Not kernel API.
- #263 — M1 part 2: `Body::volume`, `Body::shell_volume`, `Body::face_volume`; new `MeasureError::NoVolume` (task M1 stays open).
- #262 — README links point at `oakprow-labs`.
- #261 — P4-17 part 2: `sweep` refuses a swept surface that would fold, with new `ConstructError::SweepFolds { parameter, extent_ratio }`; P4-17 ticked. Two test fixtures in `sweep_boundaries.rs` scaled down.
- #260 — tests only: hand-typed attribute order of the four STEP spline entities (`export_spline_entities.rs`).
- #259 — S4 (**experimental**: not yet verified against the published ISO 10303-242; use at your own risk): `export_body` writes splines (`B_SPLINE_CURVE_WITH_KNOTS`, `B_SPLINE_SURFACE_WITH_KNOTS`, rational combined instances); no public name changes. Three tests that expected the refusal now expect the body to be written. The entity order is confirmed against STEPcode's copy of the AP242 schema (docs/adr/0259-step-export-rational-only-if-weights-differ.md).
- #258 — P5-4: `nearest_point` on `Line`, `Plane`, `Circle`, `Ellipse` and `Cylinder`, with `CurveNearest` and `SurfaceNearest` (`#[non_exhaustive]`). **Breaking** for an exhaustive `match`: `GeometryError::AmbiguousNearest { point }` (the enum is not `#[non_exhaustive]`).
- #257 — V2: STEP several pieces, both ways: several solids or surface models in one representation import as one body, and export writes one item per shell. `ExportError::MultipleShells` is no longer returned (kept); `ImportError::MultipleShells` reads "lists a shell more than once". `a_body_with_two_shells_is_refused` now expects `SolidWithoutVolume`.
- #256 — decisions: the 173 earlier entries moved from `docs/decisions.md` into `docs/decisions/` (one file each); `CLAUDE.md` and `CONTRIBUTING.md` updated (owner rule files); comments that cited `decisions.md` cite the entry's file.
- #255 — `CLAUDE.md` (decisions log) and `CONTRIBUTING.md` point at `docs/decisions/` (owner rule files).
- #254 — decisions: one file per PR under `docs/decisions/PR-<number>.md`; two entries from the initial commit retitled.
- #253 — B7 part 1: `square_sheet()` is one-sided; `is_sheet` and `can_enclose_alone` are gone. **Breaking:** new `ExportError::SolidWithoutVolume`, and `ExportError` is now `#[non_exhaustive]`; export refuses a solid whose faces are all parallel planes. Existing fixture and test names changed (see `docs/test-changes.md`); B7 stays open.
- #252 — G4 part 1: `geometry::closed_form_pcurve` for lines, circles and ellipses on a plane, rulings and circles on a cylinder (task G4 stays open).
- #251 — X2: STEP import reads the file's units (SI metre with any prefix, or a conversion-based unit) and scales lengths to millimetres; stricter: several length or angle units are refused. Import time of a many-context file is no longer quadratic. Task ticked; one test renamed.
- #250 — P4-15 part b: `end_derivatives_from_surface`, `EndSurfaceOptions` (`#[non_exhaustive]`), and new `ConstructError` variants `PathCountMismatch`, `SectionOffSurface`; measured bounds in `docs/enhancements.md` for GP (P4-15 ticked afterwards).
- #249 — M1 part 1: `Body::face_area`, `Body::shell_area`, `Body::area`, with `Measure`, `MeasureOptions` and `MeasureError` (all `#[non_exhaustive]`).
- #248 — P4-17 part 1: `sweep`, `SweepLimits` (no `Default`), `Sweep`, `SweepStop`; new `ConstructError` variants `Frame` and `SweepToleranceNotMet`; `FrameError` is now `#[non_exhaustive]` (**breaking** for an exhaustive match).
- #247 — S8a: `validate()` judges loops of lines, arcs and ellipse arcs by signed area; new `Circle2::chord_area`, `Ellipse2::chord_area`, `Fault::LoopTooThin` (task S8 stays open for splines, S8b); two half-disc tests now expect the judgement.
- #246 — G6 part 1: `Sphere` in `geometry`, a surface with an exact bounding box and the pole rule for its normal; new `GeometryError::LatitudeOutOfRange` (records, STEP refusal and the whole-sphere body come later; task G6 stays open).
- #245 — B6: `export_body` picks the model by the body's kind (solid: `MANIFOLD_SOLID_BREP`, sheet: `SHELL_BASED_SURFACE_MODEL`) and the shell by free halfedges (`OPEN_SHELL` with, `CLOSED_SHELL` without); an open box is no longer written as a closed solid; two new golden files, `one_sided_square.stp` and `open_box.stp`. No public name changes.
- #244 — P4-15 part a: `loft_with_ends` with `LoftEnd`, `EndDerivatives`, `LoftEnds` (derivatives at a loft's outer ends); new `ConstructError` variants `EndOnPoint`, `TooManyEndDerivatives` (task P4-15 stays open for part b).
- #243 — P4-12: splitting sections at matching points: `split_sections_at`, `MatchPoint`, `MatchPoints` (`#[non_exhaustive]`) and new `ConstructError` variants.
- #241 — P4-20: the genus operator: `kill_face_make_handle`, `make_face_kill_handle` and four new `TopologyError` variants.
- #242 — `CHANGELOG.md` added.
- #240 — P4-14: the sharp-section smoothness check uses `tangent_mismatch`; task ticked (tests only).
- #239 — `CollapsedSides` is `#[non_exhaustive]`, built with `CollapsedSides::new` (**breaking** for struct literals).
- #236 — P4-11: lining up sections: `LineUpOptions`, `LinedUp`, `SectionChange`, `StartMove`, all `#[non_exhaustive]`.
- #238 — P4-13 parts 2-3 and P4-14: lofts and sharp sections: `loft`, `loft_sections`, `Loft` (one value, `pieces()`), `LoftPiece`, `LoftOptions`.
- #235 — T1 part 2: linear tolerance on vertices and edges; `VertexRecord` and `EdgeRecord` gain a public `tolerance` field (**breaking** for struct literals).
- #237 — P4-13 part 1: `Parameterization::parameters_from_distances`.
- #234 — B5: STEP imports open shells as sheets: a `SHELL_BASED_SURFACE_MODEL` is a sheet (it was a solid), and an edge used once in an `OPEN_SHELL` gets a free halfedge (it was `EdgeNotPaired`). One test renamed, one changed.
- #231 — CI: rustdoc with warnings as errors, and a `test (release)` job (protected workflow, GP's yes).
