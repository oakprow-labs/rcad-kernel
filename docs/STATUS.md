# Status

Every pull request into `main` updates this file. Keep one short line per item.
The task checklist is [plan.md](plan.md). Known limits and possible
improvements are in [enhancements.md](enhancements.md). How to use the kernel as it
stands is in [usage.md](usage.md).

Release 9, version 0.9.1 (2026-12-29): the code of 0.9.0 (2026-12-28) with newer
documentation. The release before is release 8, 0.8.0.

## Milestones

- [x] Phase 1, scaffolding, primitives and structure: 17 of 17 tasks done
- [x] Phase 2, exact arithmetic: 6 of 6 tasks done. Orientation and vertex
  coincidence are exact, `validate()` and `Line::between` agree on
  coincidence, the audit of `f64` comparisons found none to move, and
  `validate()` checks each loop's winding exactly, given a per-face sense
- [x] Phase 3, NURBS and fitting: 14 of 14 tasks done. Shapes can report
  breaks and one-sided derivatives, an undefined normal is decided by one
  rule, the shape checks scale to the shape and test each smooth piece in a
  shared test-support crate, the `nurbs` crate has knot vectors, NURBS curve
  points (de Boor) with basis values, and rational derivatives to order 16
  (`NurbsCurve` is a `Curve` and the p-curve `NurbsCurve2` a `Curve2`, with a
  break at each interior knot), and the `fit` crate has its tolerance,
  parameterization, a banded Givens QR solver with a rank check, and the
  Schoenberg-Whitney check. The records live in their own `records` crate.
  A curve can have knots inserted, be split, be restricted to a range, and be
  made from unclamped knots. The shape checks accept a correct surface with
  breaks, which NURBS surfaces need. A curve can be fitted through
  every point, or near points by least squares on given knots, with its ends fixed.
  A curve can also be fitted to a tolerance: knots are added where it is worst
  until every point is within it, or the error says why it stopped. Its distance
  from the chords between its data points can be bounded, and several curves can
  be fitted to a tolerance on shared knots, as a loft needs.
  A NURBS surface can be built, gives points, partials to order 16 and a
  normal, takes weights of any size, and is a `Surface`, so it can be a face's
  surface. It takes a knot in `u` or `v` without changing shape, and gives its
  curve at constant `u` or `v`. A body with spline curves, p-curves and surfaces
  saves and loads, bit for bit for the splines. The largest difference in
  curvature between two surfaces along a shared boundary can be measured at sample
  points. A surface can be fitted to a grid of points, on given knots or to a
  tolerance. A corpus of hard inputs for fitting records what the fits do now,
  wrong answers included
- [x] Shared tracks, for phases 4 and 5: 26 of 26 tasks done. The `kernel` crate
  with the change report, its checker and a join of the reports of two steps
  (P6-1), test bodies (S2), a halfedge with no face (B1), free halfedges in
  records, checked by `validate_structure()` (B2), removing faces to open a body
  at a boundary and capping a boundary with a face (B3), a body kind, solid or
  sheet, where `validate()` refuses a solid with a free edge (B4), one-sided
  sheets (B7), a linear tolerance on vertices and edges (T1), checking with mixed
  tolerances (T2), turning a body inside out (S1), a geometric validity check of
  edges and loops (S3), p-curves fitted at their edge's parameter with a bound on
  the error, on planes, cylinders, cones, spheres, tori and splines (S7), the
  winding of every loop, curved marker paths included (S8), a check that a solid
  is the right way out (S9), `Ellipse` and `Ellipse2` (G3), closed-form p-curves
  for planes, cylinders, cones, spheres and tori (G4), `Cone` (G5), `Sphere`
  (G6), `Torus` (G7), one placement of a face's loops across a seam for every
  periodic surface (G8), moving shapes and whole bodies by a rigid transform (G1,
  G2), area and volume of faces, shells and bodies (M1), and test bodies whose
  loops close in (u, v) and whose measures meet their whole target (M1a, M1b)
- [x] Phase 4, construction operations: 33 of 33 tasks done. Curves: lines and
  circles as splines (P4-1), reverse, join and move the start (P4-2), knot
  removal (P4-3), degree elevation (P4-4), creases of curves and surfaces
  (P4-5). Surfaces: extrusion (P4-7), revolution of a line, a circle or a
  spline about an axis, up to a full turn, with which ends of the profile are
  on the axis (P4-8), as planes, cylinders, cones, spheres, tori and splines
  (P4-27), and the gap and normal angle along a
  shared boundary or a seam (P4-6). Sections: several spline curves given one
  domain, degree and knot vector, where knots closer than 2^-44 of the domain's
  length count as one, and the ruled surface between two curves, always a spline
  (P4-10). Paths: the frame at each parameter, by
  rotation-minimising double reflection, fixed direction or Frenet, from
  samples fixed by the path and the tolerance alone, so a sweep repeats bit
  for bit (P4-16). Profiles: an outer loop and holes of lines, circles and
  splines, checked to close and to lie in one plane, cut at their creases, with
  each curve's p-curve on the plane, each loop's signed area, and the loops
  turned the right way round (P4-9); whether a loop crosses itself, or a hole
  lies inside the outer loop, is not checked. Sections, lofts and sweeps (P4-11 to P4-17): lining up
  sections, splitting them at matching points, lofted surfaces (one `Loft` made of
  pieces), sharp sections and ends at a point, tangent and curvature at a loft's
  ends (from given vectors, or from a neighbouring surface), and swept surfaces
  to a tolerance that refuse a surface that would fold. Topology: the genus
  operator, a hole through a solid (P4-20). Collapsed sides: a marker on a
  halfedge that the operators and `invert` keep (P4-18), followed by the checks,
  the area and volume, and the records (P4-19). Bodies: one builder for layered
  solids and sheets, on rings of one edge or more (P4-21), extruded solids and
  sheets, with holes (P4-22, P4-23), revolved solids by a part turn or a full
  one, rings included (P4-24, P4-25), lofted and ruled bodies, with sharp
  sections and point ends (P4-28, P4-29), and swept bodies (P4-30). A revolved
  body can have spline sides and poles (P4-26), a spline side next to a
  cylinder, cone, sphere or torus (P4-26a), and cones, spheres and tori as its
  sides (P4-27); its profile cannot have holes. Hard inputs and the validation
  case are tested (P4-33), and a body from every operation is saved, loaded and
  compared (P4-32). Task by task in [Progress](#progress); how to use each is in
  [usage.md](usage.md)
- [ ] Phase 5, boolean operations: 36 of 45 tasks done for the first version.
  `kernel::boolean` is public (P5-74): it unites, intersects and subtracts two
  solids of planes and cylinders that cross cleanly, checks the result before
  returning it, and refuses the rest with a typed error. Tested end to end on
  boxes, on a box and a cylinder, on two cylinders, and on random pairs and
  chains (P5-32 to P5-35). Open: shapes that touch or share a face (P5-36 to
  P5-43; part 1 of P5-36 is in) and the audit of comparisons (P5-72). Limits are
  in enhancements.md. Task by task in [Progress](#progress)
- [ ] Later phases (features, feature tree, tessellation): designed in
  design.md, not yet broken into tasks in plan.md. They have draft briefs in
  docs/drafts/

## Progress

<!-- progress:start: one row per task in plan.md; a PR that ticks a box updates its row and every row that waited on it -->
### Phase 5, task by task: 36 of 45 done

The first boolean of two solids is every row of stages 0, 1 and 2, all done,
P5-74 included, which made it public. Stage 3, shapes that touch or share a
face, and the audit (P5-72) are open.

#### Stage 0: groundwork

| Task | | State |
|---|---|---|
| P5-1 | Choose how to build the result: sew | ✅ done |
| P5-2 | The contract of a boolean | ✅ done |
| P5-3 | Part of a curve | ✅ done |
| P5-4 | Nearest point on analytic shapes | ✅ done |
| P5-5 | Split an edge | ✅ done |
| P5-6 | Two bodies in one | ✅ done |
| P5-6a | Parent records | ✅ done |
| P5-7 | Sew two free edges | ✅ done |
| P5-9 | An independent measure of a body, for tests | ✅ done |
| P5-10 | Cell and membership oracles, for tests | ✅ done |

#### Stage 1: planes and cylinders, as surfaces

| Task | | State |
|---|---|---|
| P5-11 | Intersection results, and their checker | ✅ done |
| P5-12 | P-curves of an intersection curve | ✅ done |
| P5-13 | Plane with plane and with cylinder | ✅ done |
| P5-14 | Cylinder with cylinder, closed forms | ✅ done |
| P5-15 | Cylinder with cylinder, general | ✅ done |
| P5-16 | Edge curve with a plane or cylinder | ✅ done |
| P5-17 | Fitted edge curve with a plane or cylinder | ✅ done |
| P5-18 | Is a point in a face? | ✅ done |

#### Stage 2: solids that cross cleanly

| Task | | State |
|---|---|---|
| P5-19 | Preconditions on the two solids | ✅ done |
| P5-20 | Corpus of hard cases | ✅ done |
| P5-21 | Which faces can meet | ✅ done |
| P5-22 | New vertices | ✅ done |
| P5-23 | New arcs | ✅ done |
| P5-24 | Split the edges | ✅ done |
| P5-25 | Split faces along open chains | ✅ done |
| P5-26 | Split faces along closed curves, and place holes | ✅ done |
| P5-27 | Is a point in a solid? | ✅ done |
| P5-28 | Classify and select the faces | ✅ done |
| P5-29 | Assemble the result, with history | ✅ done |
| P5-30 | The check before returning | ✅ done |
| P5-31 | Save and load round trip, for tests | ✅ done |
| P5-32 | Boxes, end to end | ✅ done |
| P5-33 | Box and cylinder | ✅ done |
| P5-34 | Two cylinders | ✅ done |
| P5-35 | Random pairs, and chains | ✅ done |
| P5-74 | The boolean is public | ✅ done |

#### Stage 3: touching and coincident

| Task | | State |
|---|---|---|
| P5-36 | Curve with curve | 🚧 in progress: part 1 in |
| P5-37 | Edges and vertices on faces | ⏳ waits on P5-36 |
| P5-38 | Faces on one plane | ⏳ waits on P5-37 |
| P5-39 | Faces on one cylinder | ⏳ waits on P5-38 |
| P5-40 | All 2197 box pairs | ⏳ waits on P5-38 |
| P5-41 | Tangent faces | ⏳ waits on P5-39 |
| P5-42 | Branches that cross | ⏳ waits on P5-41 |
| P5-43 | A larger tolerance, asked for | ⏳ waits on P5-39 |
| P5-72 | Audit of comparisons | ⏳ waits on P5-40, P5-42, P5-43 |

### Phase 4, task by task: 33 of 33 done

| Task | | State |
|---|---|---|
| P4-1 | Conics and lines as splines, with their p-curves | ✅ done |
| P4-2 | Reverse, join, and move the start | ✅ done |
| P4-3 | Knot removal | ✅ done |
| P4-4 | Degree elevation | ✅ done |
| P4-5 | Creases | ✅ done |
| P4-6 | Position and tangent match across a boundary | ✅ done |
| P4-7 | The crate, and extruded surfaces | ✅ done |
| P4-8 | Surfaces of revolution | ✅ done |
| P4-9 | Planar profiles | ✅ done |
| P4-10 | Compatible sections, and ruled surfaces | ✅ done |
| P4-11 | Lining up sections | ✅ done |
| P4-12 | Splitting sections at matching points | ✅ done |
| P4-13 | Lofted surfaces | ✅ done |
| P4-14 | Sharp sections, and ends at a point | ✅ done |
| P4-15 | Tangent and curvature at a loft's ends | ✅ done |
| P4-16 | Frames along a path | ✅ done |
| P4-17 | Swept surfaces to a tolerance | ✅ done |
| P4-18 | The collapsed-side marker | ✅ done |
| P4-19 | Markers in the checks and records | ✅ done |
| P4-20 | A hole through a solid: the genus operator | ✅ done |
| P4-21 | The crate, and a builder for layered bodies | ✅ done |
| P4-22 | Extruded bodies | ✅ done |
| P4-23 | Profiles with holes | ✅ done |
| P4-24 | Revolved bodies: part turns, and solids on the axis | ✅ done |
| P4-25 | Rings | ✅ done |
| P4-26 | Revolved bodies with spline sides, and poles | ✅ done |
| P4-26a | A spline side next to a cylinder | ✅ done |
| P4-27 | Cones, spheres and tori from revolution | ✅ done |
| P4-28 | Lofted and ruled bodies | ✅ done |
| P4-29 | Lofted bodies with sharp sections and point ends | ✅ done |
| P4-30 | Swept bodies | ✅ done |
| P4-32 | Acceptance: every operation through saving and loading | ✅ done |
| P4-33 | Hard inputs, and the validation case | ✅ done |

### Shared tracks, task by task: 26 of 26 done

| Task | | State |
|---|---|---|
| B1 | A halfedge may have no face | ✅ done |
| B2 | Free halfedges in records and `validate_structure()` | ✅ done |
| B3 | Operators that remove and add a face at a boundary | ✅ done |
| B4 | Body kind | ✅ done |
| B7 | One-sided sheet fixtures; drop `is_sheet` | ✅ done |
| T1 | Storage, setters and records | ✅ done |
| T2 | Checking with mixed tolerances | ✅ done |
| S0 | The `kernel` crate, empty | ✅ done |
| P6-1 | One change report for every operation | ✅ done |
| S1 | Invert a body | ✅ done |
| S2 | Bodies for tests | ✅ done |
| S3 | Geometric validity check | ✅ done |
| S7 | Fit a p-curve at its edge's parameter | ✅ done |
| G3 | `Ellipse` and `Ellipse2` | ✅ done |
| G4 | Closed-form p-curves in `geometry` | ✅ done |
| G5 | `Cone` | ✅ done |
| G6 | `Sphere` | ✅ done |
| G7 | `Torus` | ✅ done |
| G8 | Seam placement shared by all periodic surfaces | ✅ done |
| G1 | Rigid transforms of shapes | ✅ done |
| G2 | Transform a body | ✅ done |
| M1 | Volume and area | ✅ done |
| M1a | Test bodies close their loops in (u, v) | ✅ done |
| M1b | A shell or body meets its whole target | ✅ done |
| S8 | Winding of every loop | ✅ done |
| S9 | A solid is the right way out | ✅ done |


✅ done · 🚧 in progress: part is merged, the box is not ticked · 🔜 ready: everything
it depends on is done · ⏳ waits on the tasks named
<!-- progress:end -->

## Latest numbers

- 7115 tests pass: CI's `cargo nextest run --workspace --all-features
  --profile ci` (7017 tests) plus `cargo test --doc --workspace --all-features`
  (98), from the `test (ubuntu-latest)` job of CI run 52316521381 on 76f7f04c,
  the merge queue run of #485.
- Freeze checks for release 9: see the pull request into main.
- Release 8: 6040 tests passed: CI's `cargo nextest run --workspace --all-features` (5944
  tests) plus `cargo test --doc --workspace --all-features` (96), from the
  `test (ubuntu-latest)` job of CI run 51878865457 on 4e24479, the head of #417.
  Its files are the same as those of the frozen commit 3636ad5, whose merge
  queue run skipped the tests for that reason.
- Freeze checks for release 8: see the pull request into main.
- Freeze checks for release 7: see the pull request into main.
- Freeze stress test for release 6: no freeze stress test was run.
- Freeze stress test for release 5: not run. GP approved opening the PR into `main` right after the removal in #328 (2026-12-19).
- Release 4's freeze stress test on fa21360 (the freeze commit 7469308 adds the
  fixes #271 and #272): about 6.7 million cases in 14 shards, each with a verify
  stage, plus a rerun of a tightened genus check.
  Confirmed and fixed: VA-2, a shell or body that missed its error target
  reported one face's measure instead of the whole (#271); mut-7, the upper edge
  of `chord_area`'s weight range had no test (#272). Confirmed and recorded in
  enhancements.md: the area bound can be exceeded by a few ulps of evaluation
  (VA-1), and the sign of one term of the rational area bound is untested
  (mut-11). Mutation of `chord_area`: 14 mutants; mut-2 and mut-5 equivalent.
  Rerun on the freeze commit 7469308: mutation of the release's other new
  code (`chord_area`, `rational_area`, `validate`, `measure`, `sweep`):
  18 mutants, 11 killed, 7 survived, 1 skipped. Confirmed and fixed: mut-21, a
  knot multiplicity above the degree plus one had no test (#274). Equivalent:
  mut-10, mut-23, mut-26, mut-28. Recorded in enhancements.md as untestable:
  mut-27 and mut-29, two sweep checks at an exact tie. Five more mutants of
  `measure`'s sums and best-measure choice: four killed, one equivalent (a tie
  of equal errors). The volume and area shard, rerun with checks of the
  `ErrorNotReached` payload, 122,209 cases: no fault in the payload, shell or
  `max_points` checks; confirmed that the VA-1 excess reaches 3.7 times the
  bound on rotated bodies about 1000 mm from the origin (enhancements.md
  updated).
- Added to the same release after the freeze (b7fdb36, T1 part 1,
  `Tolerance::with_linear_at_least`): about 97 million cases, 7 mutants, all
  killed, no fault. The full suite passed in release and debug.
- Freeze stress test on a7796c9 (B4; the freeze commit cfeacd1 differs from it
  only in one sentence of usage.md): four shards with a verify stage, on
  `validate()` against free edges, records and JSON, the callers that make or
  change a body, and 11 mutants of the B4 code, all killed. No fault. Confirmed
  and already recorded: a record round trip can move the last bit of a direction
  (records hold constructor inputs; docs/adr/0033-geometry-saved-as-enum-records.md). Confirmed and fixed
  in #227: usage.md named too few of the `kind` values that load. The full suite
  passed in release and debug.
- Freeze stress test on 2cd10a7 (G7 part 4, B3 parts 2 and 3, S1; the freeze
  commit 5a03bb5 differs from it only in README.md): about 25.0 million cases in
  12 shards, each with a verify stage. No new fault. Confirmed and already
  recorded: merging near knots changes a curve by more than the returned bound
  (up to 1.3e-10 at size 20; enhancements.md, "Merging knots has no bound on the
  change of shape"). Confirmed and fixed in #221: two README lines still said the
  torus is not saved. Mutation of `cap_boundary`, `remove_faces`, `invert` and
  the torus record: 23 mutants, 21 killed, 2 equivalent. The full suite passed in
  release and debug.
- Freeze stress test on 7b5ec28 (P4-10 and B3 part 1; the freeze commit 45b819d
  differs from it only in docs and one doc comment): about 8.5 million cases in 5
  shards. Confirmed and documented in #212: merging near knots can change a curve
  by more than the docs said when its own knots are close together (2.2e-10 mm at
  size 20). Mutation checks, run before the freeze on the same logic: 18 mutants,
  17 killed, 1 equivalent. The full suite passed in release and debug.
- Freeze stress test on 1a180ef (P4-8, P4-9, P4-16 and G7 parts 1 to 3): about
  1,363,000 cases in 12 shards, each with a verify stage. Confirmed and fixed or
  documented: RB-1, `revolve_circle` refused an arc clear of the axis (fixed in
  #191); profile-rules-1, a reversed full-turn domain one ulp short of what the
  doc promised (documented in #190, with an entry in enhancements.md).
  Confirmed and left as they are: FB-1, `double_reflection` skips a reflection
  when the chord's squared length overflows (chord above about 1.3e154), and
  profile-rules-2, a full-turn circle of radius 4e10 mm or more is refused with
  `Gap`; both are far beyond `MAX_MM` (1e6). Mutation: torus and
  profile 12 mutants, 11 killed, 1 equivalent (the bounding box's `v_end` rim);
  revolve, rerun after #191, 15 of 15 killed; frames 12 mutants, 9 killed, M2
  equivalent, and M4 and M7 killed by the tests #192 added. The full suite passed
  in release and debug.
- Freeze stress test on 2827a62: 12 shards, each with a verify stage, found no
  confirmed fault. Mutation reruns: `tangent_mismatch` 12 of 12 killed, the
  report join 14 of 14, B2's rules 13 of 14 plus one equivalent mutant (the
  `WireEdge` branch in the Euler-Poincaré check, which `check_edges` makes
  unreachable by refusing the same case first).
- The coincidence check in `validate_structure()` is no longer cubic in a
  cluster of coincident vertices: 16000 at one point take 4 ms (release), not
  hours; a cluster of distinct ones is quadratic. Same answers, same vertex.

## In progress

See the [open pull requests](https://github.com/oakprow-labs/rcad-kernel/pulls).
Tasks with a part landed and a part still open: P5-36 (curve with curve, part 1
in).

## Changes to the API

- Breaking (#477): the crates are renamed `rcad-<crate>`, and code writes
  `rcad_<crate>`.
- `kernel`: `boolean`, `BooleanRole` and `BooleanResult::report` are new (#465),
  and `BooleanFault` gains `UnsupportedPair` and `Unsolved`,
  `InvalidOperandCause` `UnrelatedIdSources`. Breaking: `BooleanOptions` is no
  longer `Copy`. `LoftError` gains `CrossesCap` and `CapUndecided`, and
  `loft_solid` refuses a side through a flat cap (#439). `revolve_solid` builds
  spline sides in part turns and rings and next to a cylinder, cone, sphere or
  torus, and cones, spheres and tori (P4-26, P4-27).
- `construct`: breaking: `RevolvedSurface` gains `Cone`, `Sphere` and `Torus`
  and is now `#[non_exhaustive]`. Behaviour: a slanted line and an arc revolve
  into those types, and `revolve_circle` refuses some arcs that it accepted.
- `records`: breaking for a `match` that lists every variant: `SurfaceRecord`
  gains `Sphere` (G6).
- `intersect`: `intersect_curve_curve` is new (P5-36, part 1), with
  `CurveCurveIntersection`, `CurveCurvePoint` and `CurveOverlap`.
  `IntersectError` gains `CurveNotOnSurface` and `SingularIntersection`, and
  `intersect_surfaces` answers more pairs of cylinders (P5-14, P5-15).
- `fit`: `fit_pcurve` and `pcurve_error_bound` take cones, spheres and tori,
  which were `UnsupportedSurface`, and `fit_pcurve` needs no map on them (S7,
  #461).
- `topology`: behaviour: `validate()` judges loops with curved marker paths
  (S8), and some areas and volumes change (#461, #467).
- Licence: AGPL-3.0-only (#415). Earlier commits and releases keep the licence
  they were published under.
- `kernel`: `extrude_solid`, `extrude_sheet` and `ExtrudeError` (P4-22);
  `revolve_solid` and `RevolveError` (P4-24 to P4-26); `loft_solid`,
  `loft_sheet`, `LoftBodyOptions` and `LoftError` (P4-28, P4-29);
  `sweep_solid`, `sweep_sheet`, `SweepBodyOptions`, `SweepPlacement` and
  `SweepError` (P4-30) are new.
- `construct`: `sweep_loops` is new, and `LoftSection` gains `segments` and
  `is_sharp`. Behaviour: `sweep` checks one more place in each span, and sweeps
  long spirals.
- `intersect`: `intersect_surfaces` is new (P5-13), for two planes and a plane
  with a cylinder. `IntersectError` gains `BudgetExceeded` and
  `ToleranceNotMet`. `intersect_curve_surface` now answers for splines (P5-17),
  and some answers about ends of curves change.
- `fit`: `pcurve_error_bound`, `fit_pcurve`, `PcurveLimits`, `PcurveFit` (S7),
  `interpolate_curve_local` and `interpolate_curve_local_2d` are new. Breaking:
  `FitError` is now `#[non_exhaustive]`, with six new variants. Behaviour: a
  surface fit keeps a grid side that is one point.
- `nurbs`: `derivative_bounds` on `NurbsCurve`, `NurbsCurve2` and
  `NurbsSurface` is new.
- `topology`: `Body::signed_shell_volume` is new (S9). Behaviour:
  `validate_geometry` refuses a solid that is inside out or whose volume cannot
  be told from zero (`GeometricError::ShellInsideOut`, `ShellUndecided`). Area
  and volume are right at more surface breaks.
- `kernel`: `build_layered` is new (P4-21), with `LayeredGeometry` (`solid`,
  `sheet`, `with_layer`), `LayeredRing`, `LayeredSides`, `LayeredSurface`,
  `LayeredBody`, `LayeredRole`, `LayeredPart` and `LayeredError`. Provisional
  until GP approves.
- `topology`: `CollapsedSideMarker`, `HalfEdge::collapsed_side`,
  `Body::set_collapsed_side` and `Body::remove_collapsed_side` are new (P4-18),
  with `TopologyError::CornerHasMarker`: operators refuse a marked corner they
  would change. `MisfitKind::CollapsedSideOffVertex` and `CollapsedSideRecord`
  are new (P4-19). Breaking: `HalfEdgeRecord` gains `collapsed_side`, which
  breaks code that builds one by hand; JSON without a marker is unchanged.
  Behaviour: `validate_geometry()` now refuses a missing or wrong marker.
  Provisional until GP approves.
- `intersect`: `intersect_curve_surface` now answers for a circle or an ellipse
  with a cylinder, which gave `UnsupportedCurve` (P5-16). No new name.
- `kernel`: `check_operands` is new (P5-19): it checks the preconditions of a
  boolean and hands both bodies back inside the error on a refusal. `locate_in_face`,
  `PointInFace` and `LocateError` (non-exhaustive) are new (P5-18): whether a point
  is inside a face, outside it, or on one of its edges or vertices, for faces on a
  plane, cylinder, cone, sphere, torus or spline surface. `kernel` now depends on
  `geometry` and `nurbs`. Provisional until GP approves.
- `numeric`: `within_or_at` is new (P5-19), beside `coincident`, and `Tolerance`
  gains the constants `DYNAMIC_RANGE` and `GUARD_BAND` and the
  methods `max_extent` and `guard_band`.
- `geometry`: `nearest_point` on `Cone`, `Sphere` and `Torus` is new (P5-4, second
  half), and `CurveNearest::new` and `SurfaceNearest::new` are new, so that other
  crates can build the non-exhaustive results. `nurbs`: `NurbsCurve::nearest_point`
  and `NurbsSurface::nearest_point` are new. Provisional until GP approves.
- `intersect`: `intersect_curve_surface` is new (P5-16), with
  `CurveSurfaceIntersection`, `CurveSurfacePoint` and `IntersectError`: where a
  line meets a plane or a cylinder, and where a circle or an ellipse meets a
  plane. Circles and ellipses with a cylinder give `UnsupportedCurve`. The result
  types of intersecting two surfaces are new (P5-11, part 1): `SurfaceIntersection`,
  `IntersectionCurve`, `IntersectionPoint`, `Contact` and `Facing`. Nothing else
  changed.
- `topology`: `Body::parents` and `Body::set_parents` are new (P5-6a): the entities
  an entity came from, by stable ID. `BodyRecord` gains `parents`, left out of
  JSON when empty, which breaks code that builds one by hand.
- `geometry`: `place_loops` is new (G8), with `LoopPcurve`, `SeamError` and
  `FaceExtent` (non-exhaustive): one placement of a face's loops across a seam, for
  a cylinder, cone, sphere or torus.
- `topology`: `Body::copy_from`, `Body::copy_from_with_new_ids`, `Body::duplicate`
  and `Body::renew_id` are new (P5-6), with `IdMap`. `Body::sew_edges` and
  `Body::cut_edge` are new (P5-7). `Body::split_edge_make_vertex` and
  `Body::join_edges_kill_vertex` are new (P5-5), with `TopologyError::
  VertexHasOneEdge`. `Body::transform` is new (G2). `Body::validate_geometry` is
  new (S3), with `GeometricError`.
- `kernel`: `Operation`, `Operand`, `BooleanOptions`, `BooleanResult`,
  `BooleanError`, `BooleanFault` and `InvalidOperandCause` are new (P5-2): the
  contract of a boolean. New crate `intersect`, empty at first.
- `geometry`: `Curve::moved` and `Surface::moved` are new required trait methods
  (G1, parts 2 and 3), so an implementor outside the crate must add them.
  `Curve::restricted` and `Curve2::restricted` are new (P5-3): the part of a curve
  over a smaller range. `closed_form_pcurve` now also answers for cones, spheres
  and tori (G4).
- `nurbs`: `NurbsCurve::pcurve_on_plane` is now public. `NurbsCurve2::chord_area` is new (S8b), and `topology` now
  depends on `nurbs`. Behaviour: `validate()` judges loops with spline p-curves,
  and a loop whose area cannot be computed gives `Fault::LoopTooThin`.
- `topology`: `Body::volume`, `Body::shell_volume` and `Body::face_volume` are
  new (M1, part 2), with `MeasureError::NoVolume`. `Body::face_area`,
  `Body::shell_area` and `Body::area` are new (M1, part 1), with `Measure`,
  `MeasureOptions` and `MeasureError` (all non-exhaustive).
- `construct`: `ConstructError::SweepFolds` is new (P4-17, part 2): `sweep`
  refuses a surface that would fold. `sweep`, `SweepLimits`, `Sweep` and
  `SweepStop` are new (P4-17, part 1), with `ConstructError::Frame` and
  `SweepToleranceNotMet`. Breaking for a `match` that lists every variant:
  `FrameError` is now `#[non_exhaustive]`.
- `geometry`: `nearest_point` on `Line`, `Plane`, `Circle`, `Ellipse` and
  `Cylinder` is new (P5-4), with `CurveNearest` and `SurfaceNearest`. Breaking
  for a `match` that lists every variant: `GeometryError` gains
  `AmbiguousNearest`.
- `topology`: `is_sheet` is gone (B7, part 1): a body's model follows its kind.
- `geometry`: `closed_form_pcurve` is new (G4, part 1). `Sphere` is new (G6,
  part 1), with `GeometryError::LatitudeOutOfRange`. `Circle2::chord_area` and
  `Ellipse2::chord_area` are new (S8a), and `topology::Fault` (non-exhaustive)
  gains `LoopTooThin`. Breaking for a `match` that lists every variant:
  `GeometryError` gains `AmbiguousNearest` and `LatitudeOutOfRange`.
- `construct`: `end_derivatives_from_surface` is new (P4-15, part b), with
  `EndSurfaceOptions`, and `ConstructError` gains `PathCountMismatch` and
  `SectionOffSurface`. `loft_with_ends`, `LoftEnd`, `EndDerivatives` and
  `LoftEnds` are new (part a), with `ConstructError::EndOnPoint` and
  `TooManyEndDerivatives`.
- `construct`: `split_sections_at`, `MatchPoint` and `MatchPoints` are new
  (P4-12), with seven new `ConstructError` variants. `loft`, `loft_sections`,
  `Loft` (one value, read with `pieces()`), `LoftPiece` and `LoftOptions` are new
  (P4-13, P4-14). `LineUpOptions`, `LinedUp`, `SectionChange` and `StartMove` are
  new and non-exhaustive (P4-11). Breaking: `CollapsedSides` is now
  non-exhaustive, built with `CollapsedSides::new`. `Parameterization::
  parameters_from_distances` in `fit` is new.
- `topology`: `Body::kill_face_make_handle` and `Body::make_face_kill_handle`
  are new (P4-20), with `TopologyError::SameFace`, `DifferentShells`,
  `NotInnerLoop` and `ShellWouldSplit`. Breaking: `VertexRecord` and
  `EdgeRecord` gain a public `tolerance` field (T1, part 2), which breaks code
  that builds one by hand.
- `numeric`: `Tolerance::with_linear_at_least` is new (T1, part 1): the
  tolerance with its linear value raised to a given one, if that is larger.
  Nothing else changed.
- `topology`: `BodyKind` (non-exhaustive: `Solid`, `Sheet`), `Body::kind` and
  `Body::set_kind` are new (B4). Breaking behaviour: `validate()` now fails with
  the new `Fault::FreeEdgeOnSolid` on a solid with a free edge, so a body opened
  with `remove_face` passes only once it is set to a sheet. `records`/`topology`:
  `BodyRecord` gains `kind`, which breaks code that builds one by hand; a
  solid's JSON is unchanged. Nothing else changed.
- `records`: Breaking for a `match` that lists every variant: `SurfaceRecord`
  gains `Torus` (G7). Nothing else changed.
- `topology`: `Body::cap_boundary`, `Body::remove_faces` (B3, parts 2 and 3)
  and `Body::invert` (S1) are new. `TopologyError` (non-exhaustive) gains
  `NotFreeHalfEdge`. Nothing else changed.
- `construct`: `make_compatible` and `ruled_surface` are new, with
  `CompatibleCurve`, `DomainMap`, `RuledSurface` and `KNOT_MERGE_FRACTION` (P4-10).
  Breaking: `ConstructError` is now `#[non_exhaustive]`, so a `match` on it
  outside the crate needs a `_` arm. It gains `NoCurves`, `UnequalEndWeights`,
  `MixedClosure` and `KnotAtEnd`. Nothing else changed.
- `topology`: `Body::remove_face` is new (B3, part 1). `TopologyError`
  (non-exhaustive) gains `LoopHasNoEdges`, `OnlyFaceOfShell`, `EdgeWouldBeWire`
  and `PinchedBoundary`. Nothing else changed.
- `geometry`: `RigidTransform` is new (G1, part 1), with `IDENTITY`, `new`,
  `frame`, `apply_point`, `apply_vector`, `apply_frame`, `compose` and `inverse`.
  It is not yet applied to shapes or bodies. Nothing else changed.
- `geometry`: `SignedArea` is new (S8, part 1): a signed area in (u,v) with a
  rounding bound, with `ZERO`, `new`, `value`, `bound`, `winding`, `reversed`,
  `plus` and `polygon`. Nothing else uses it yet. Nothing else changed.
- `geometry`: `Torus` is new, with `new`, `frame`, `major_radius`, `minor_radius`
  and `axis_distance`, and it is a `Surface` with an exact bounding box.
  Breaking for a `match` that lists every variant: `GeometryError` gains
  `TorusReachesAxis`. Not yet in `records`. Nothing else changed.
- `construct`: `revolve_line`, `revolve_circle` and `revolve_spline` are new,
  with `Revolution`, `RevolvedSurface`, `RevolutionMap` and `CollapsedSides`.
  Breaking for a `match` that lists every variant: `ConstructError` gains
  `InvalidAngle`, `ProfileOnAxis`, `ProfileNotInAxisPlane` and
  `ProfileCrossesAxis`. Nothing else changed.
- `construct`: `PathFrames`, `FrameRule`, `frenet_frame`, `fixed_direction_frame`
  and `double_reflection` are new, with `FrameError` and the constants
  `INITIAL_STEPS_PER_PIECE`, `STEP_ERROR` and `MAX_STEPS`. `Profile`,
  `ProfileCurve`, `ProfileEdge`, `ProfileLoop`, `LoopIndex` and
  `PLANARITY_FRACTION` are new, and `ConstructError` gains `InvalidCreaseAngle`,
  `EmptyLoop`, `Gap`, `Crease`, `NoPlane`, `NotPlanar` and
  `AreaTooSmall`. Nothing else changed.
- `topology`: Breaking: `HalfEdgeRecord`'s `parent_loop` and `pcurve` are
  `Option`, and a halfedge on a face writes the same JSON as before.
  `Body::record` saves a free halfedge instead of refusing it. `LoadError` (non-exhaustive) gains
  `LoopWithoutPcurve` and `PcurveWithoutLoop`. `validate_structure()` accepts
  free halfedges that keep the rules, and `Fault` (non-exhaustive) gains
  `BoundaryNotClosed`, `WireEdge` and `PinchedBoundary`.
- `geometry`: new `tangent_mismatch`, with `TangentMismatch`: the largest gap
  and the largest angle between normals found along a shared boundary, from the
  same samples as `curvature_mismatch`. It reuses `BoundarySide`, `PathSide`,
  `WorstSample` and `NormalScale`. No new error variant, and
  `curvature_mismatch` behaves as before. Nothing else changed.
- `geometry` and `records`: `Cone` is new. Breaking for a `match` that lists
  every variant: `GeometryError` gains `InvalidHalfAngle`, `ConeIsCylinder`,
  `ConeIsPlane` and `PastApex`, and `SurfaceRecord` gains `Cone`. Nothing else
  changed.
- New crate `construct`: `extrude_line`, `extrude_circle` and `extrude_spline`,
  with `Extrusion`, `ExtrudedSurface`, `ParameterMap` and `ConstructError`.
  Nothing else changed.
- `nurbs`: `find_creases`, `break_angle`, `angle_between`, `Crease` and
  `CreaseError` are new, with `NurbsCurve::split_at_creases`.
  `find_surface_creases`, `SurfaceCrease`, `SurfaceCreases`,
  `SurfaceDirection` and `CREASE_SAMPLES_PER_SPAN` are new, with
  `NurbsSurface::split_at_creases`, `split_at_u` and `split_at_v`. Nothing
  else changed.
- `geometry` and `records`: `Ellipse` and `Ellipse2` are new. Breaking:
  `Curve2Record::build` takes a `Tolerance`, and a `match` that lists every
  variant of `CurveRecord` or `Curve2Record` needs an arm for `Ellipse` or
  `Ellipse2`.
- `nurbs`: `elevate_degree` on `NurbsCurve` and `NurbsCurve2` is new, with
  `DegreeElevation`. Breaking for a `match` that lists every variant:
  `NurbsError` gains `ElevationFailed`. Nothing else changed.
- `nurbs`: `remove_knot` on `NurbsCurve` and `NurbsCurve2` is new, with
  `KnotRemoval`. Breaking for a `match` that lists every variant: `NurbsError`
  gains `InvalidTolerance`. Nothing else changed.
- `nurbs`: `reversed`, `join` and `with_start` on `NurbsCurve` and `NurbsCurve2`
  are new. Breaking for a `match` that lists every variant: `NurbsError` gains
  `KnotsCollide`, `DegreeMismatch`, `JoinGap`, `NotClosed`, `UndefinedTangent`
  and `Crease`. Nothing else changed.
- `fit`: `approximate_surface` and `approximate_surface_control_points` are new,
  with `SurfaceLimits`, `SurfaceApproximation` and `GridApproximation`. They add
  knots in either direction until a surface is within a tolerance of every point
  of a grid. Breaking for a `match` that lists every variant: `FitError` gains
  `SurfaceToleranceNotMet`, and `ParameterFault` gains `NonFinite` and
  `EmptyDomain`. Nothing else changed.
- `fit`: `least_squares_surface` and `least_squares_surface_control_points` are
  new: the surface on given knots nearest to a grid of points. Breaking for a
  `match` that lists every case: `ParameterFault` gains `NotSorted`,
  `OutOfDomain`, `SchoenbergWhitney` and `RankDeficient`. Nothing else changed.
- `fit`: `grid_parameters` is new, with `GridParameters`, `Direction` and
  `ParameterFault`. It gives a grid of points one list of parameters in each
  direction. Breaking for a `match` that lists every variant: `FitError` gains
  `GridCountMismatch`, `CollapsedGrid` and `GridParameters`. Nothing else changed.
- `geometry`: new `curvature_mismatch`, with `BoundarySide`, `PathSide`,
  `CurvatureMismatch` and `WorstSample`: the largest difference in normal
  curvature found along a shared boundary. Breaking for a `match` that lists
  every variant: `GeometryError` gains `BoundaryGap`. Nothing else changed.
- `geometry`: new `NormalCurvatures` (`new`, `reversed`, `largest_difference`):
  the normal curvatures of a surface at a point. Nothing else changed.
- `fit`: `approximate_curves_shared`, `approximate_curves_shared_2d` and
  `approximate_shared_control_points` are new, with `PointSet3`, `PointSet2`,
  `RowSet`, `SharedCurves`, `SharedCurves2` and `SharedApproximation`. They fit
  several curves on one knot vector, each to its own points. `FitError` gains
  nothing: `NoCurves` and `DomainMismatch` (added with the approximation) can now
  be returned. Nothing else changed.
- `fit`: `curve_sag_bound` and `curve_sag_bound_2d` are new: an upper bound, to
  rounding, on how far a curve is from the straight lines between its data
  points. It is separate from the approximation, and does not decide whether one
  succeeds. Nothing else changed.
- `fit`: `approximate_curve`, `approximate_curve_2d` and
  `approximate_control_points` are new, with `ApproximationLimits`,
  `CurveApproximation`, `CurveApproximation2`, `RowApproximation` and
  `StopReason`. They add knots where a fit is worst until every point is within
  a tolerance. Breaking for a `match` that lists every variant: `FitError` gains
  `EmptyDomain`, `ToleranceNotMet`, `NoCurves` and `DomainMismatch`. Nothing else
  changed.
- `records`: new `SurfaceRecord::NurbsSurface`, with JSON kind `NurbsSurface`.
  Breaking: a `match` that lists every variant needs one more arm, and
  `SurfaceRecord` is no longer `Copy`. Existing JSON is unchanged, and a program from before this change refuses a file with one. Nothing else changed.
- `nurbs`: `NurbsSurface::{insert_knot_u, insert_knot_v, curve_at_u, curve_at_v}`
  are new. The first two add a knot and leave the shape alone; the others give
  the `NurbsCurve` at a constant parameter. No new error variant. Nothing else
  changed.
- Breaking: `CurveRecord::build`, `SurfaceRecord::build` and
  `Curve2Record::build` return `RecordError`, not `GeometryError`. New
  `records::RecordError` (`Geometry`, `Nurbs`; non-exhaustive), with `Display`,
  `Error` and `From` for both. `topology::LoadError::Geometry` holds a
  `RecordError` and converts from it; its text is unchanged. `CurveRecord`,
  `Curve2Record`, `EdgeRecord` and `HalfEdgeRecord` are no longer `Copy`.
  `records` now depends on `nurbs`.
- `records`: new `KnotVectorRecord`, `CurveRecord::NurbsCurve` and
  `Curve2Record::NurbsCurve2`. A `match` that lists every variant needs one more
  arm. JSON: new kinds `NurbsCurve` and `NurbsCurve2`; existing JSON is
  unchanged, and a program from before this change refuses a file with one.
- Breaking: `CurveRecord`, `SurfaceRecord`, `Curve2Record`, `RangeRecord` and
  `FrameRecord` move from `geometry` to the new `records` crate (import path
  only; names, fields and JSON are unchanged). `Curve::record()`,
  `Curve2::record()` and `Surface::record()` are gone, replaced by
  `CurveRecord::of(&dyn Curve)`, `Curve2Record::of` and `SurfaceRecord::of`,
  which return `None` for a shape they do not know. Each shape trait has a
  required method `as_any(&self) -> &dyn Any`, so implementors must be
  `'static`; a shape from outside the crate must add it. `geometry`'s `serde`
  feature now covers only points, vectors and `Winding`; `topology`'s `serde`
  feature turns on `records/serde`. Added: `Line::{origin, direction}`,
  `Line2::{origin, velocity}`, `Circle2::{centre, start, winding}`,
  `Plane::frame`, `Cylinder::{frame, radius}`, and `Circle::{frame, radius}`
  are now public.
- `topology`: `StableId::new(u64)`, `IdSource::last()` and
  `IdSource::next_id()` are new or newly public, so that import can restore
  IDs and give fresh ones. Nothing else changed.
- `Face::same_sense()` and `Body::set_face_sense()` are new, and `FaceRecord`
  has a new `same_sense` field, left out of JSON when `true` and read as `true`
  when absent (`#[serde(default, skip_serializing_if)]`), so existing JSON is
  unchanged. A new public field breaks code that builds a `FaceRecord` by hand.
- `validate()` now checks loop winding, with new faults `WrongLoopWinding` and
  `DegenerateLoop`. `Body::validate_structure()` is the old `validate()`, for
  bodies part-built with the Euler operators; `Body::from_record` uses it, so
  a record without senses still loads.
- `nurbs`: added `NurbsSurface`, with `new`, accessors and `point_at`.
- `fit`: added `interpolate_curve`, `interpolate_curve_2d`,
  `interpolate_control_points`, `interpolation_knots` and
  `INTERPOLATION_RESIDUAL_MAX`. `FitError` gains `NonFiniteParameter`,
  `RepeatedParameter`, `TooFewConditions`, `ConditionCountMismatch`,
  `EndParameterMismatch` and `NotInterpolated`.
- `fit`: added `least_squares_curve`, `least_squares_curve_2d`,
  `least_squares_control_points` and `EndCondition`. Breaking for a `match` that
  lists every variant: `FitError` gains `PointCountMismatch`,
  `TooManyDerivatives`, `TooManyEndConditions`, `NonFiniteStart`, `NonFiniteEnd`
  and `Nurbs`.
- New crate `fit`: `FitTolerance`, `Parameterization` (`UNIFORM`,
  `CENTRIPETAL`, `CHORD_LENGTH`, `parameters`, `parameters_2d`),
  `BandedLeastSquares`, `Solution`, `RANK_RATIO_MIN`,
  `check_schoenberg_whitney`, `FitError`. Nothing else changed.
- New crate `nurbs`: `KnotVector`, `NurbsCurve` (`point_at`), `BasisValues`, `NurbsError`, `MAX_DEGREE`, `MAX_KNOT`. Nothing else changed.
- `nurbs`: `NurbsCurve` implements `Curve` (derivatives to order 16, a break at
  each distinct interior knot, the control points' box). New `NurbsCurve2`, the
  p-curve, with the same constructor and accessors, implements `Curve2` only.
  Evaluation errors become `GeometryError` through the traits. Nothing else
  changed.
- `nurbs`: `point_at` now handles any positive finite weights, including subnormal, near-`MAX` and weights further apart than an `f64` ratio can hold (ordinary weights give the same bits as before); enhancements.md lists what is still off at extreme values. Derivatives now do too, where they gave `Overflow` or a wrong number for weights over about 250 decades apart; `Overflow` now means a derivative, or the terms it is summed from, is too large for an `f64`. `fit`: `BandedLeastSquares::new` returns the new `FitError::ShapeTooLarge` for a size that overflows or cannot be allocated, instead of panicking; `RankDeficient` names the first column when the smallest diagonals tie. Nothing else changed.
- `nurbs`: `NurbsCurve::insert_knot(u, times)` and `NurbsCurve2::insert_knot` are new. `NurbsError` gains `KnotNotInside` and `WeightsTooFarApart`, so a `match` that lists every variant needs two more. Nothing else changed.
- `nurbs`: `NurbsCurve::{split, restrict, from_unclamped}` and the same on `NurbsCurve2` are new. `NurbsError` gains `EmptyDomain`, so a `match` that lists every variant needs one more. Nothing else changed.
- New crate `kernel`, over `topology`. It is empty. Nothing else changed.
- `kernel`: `Report`, `Entry`, `Fate`, `Kind`, `EntityRef`, `Inventory` and
  `ReportError` are new: the change report and its checker, `Report::check`.
  The crate was empty. Nothing else changed.
- `kernel`: `Report::join` and `JoinError` are new. Nothing else changed.
- New crate `test-bodies`, for tests, never published: `block`, `block_with_blind_hole`,
  `cylinder` and `half_cylinder` each give a `TestBody`: a body and its `Facts`
  (counts, area and volume), at a placement given as a `Frame` and a `Tolerance`.
  Sizes go up to `MAX_MM`. Nothing else changed.
- Breaking: `HalfEdge::parent_loop()` and `HalfEdge::pcurve()` return `Option`,
  `None` for a free halfedge (one with no face on its side), which nothing can
  make yet. `TopologyError::FreeHalfEdge` is new; the Euler operators and
  `Body::record` return it for a free halfedge. Records and JSON are unchanged.
- `nurbs`: `NurbsSurface` implements `Surface`. Partials to order 16 for any degrees, a break at each distinct interior knot, `normal` along `S_u x S_v` (`UndefinedNormal` at a zero partial or a sine of 16 EPSILON or less), and the control points' box. `checked_normal` is the trait's own. At first, weights more than 2^100 apart gave `Overflow`; the next entry removes that. The record came later too (see `SurfaceRecord::NurbsSurface`, above). Nothing else changed.
- `nurbs`: `NurbsSurface` derivatives and normals now handle any positive finite weights, including subnormal and near-`MAX` ones and weights further apart than an `f64` ratio can hold; ordinary weights give the same bits as before. They returned `Overflow` for weights over 2^100 apart; now `Overflow` means a partial, or the terms it is summed from, is too large for an `f64`. Nothing else changed.
- `nurbs`: `NurbsCurve::from_line` and `NurbsCurve::from_circle` are new, and so is `AngleMap` (`from_circle`, `domain`, `joins`, `angle_at`, `parameter_at`). A circle's spline has the circle's domain but not its angle as parameter; `AngleMap` converts. `nurbs` uses `numeric` in its tests. Nothing else changed.
- `nurbs`: `NurbsCurve::from_line_on_plane` and `NurbsCurve::from_circle_on_plane` are new: they give a line or circle as a spline with its p-curve on a plane, from a `Frame` and a `Tolerance`. Breaking for a `match` that lists every variant: `NurbsError` gains `NotOnPlane`. `nurbs` now depends on `numeric` directly. Nothing else changed.
