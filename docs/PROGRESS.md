# Progress

What each part of rcad does today, and how well that is checked. The README's
status table, score badge and progress map summarise this page. Task-by-task progress is in
[plan.md](plan.md), and release-by-release progress in [STATUS.md](STATUS.md).

The states were read from the code at commit `90667b68`. A verified or
unchecked row cites the test it rests on; a partial or missing row cites the open task or known limit. Where nothing measures a
feature, it is marked unchecked rather than guessed. Test support, such as the
measure in `test-bodies`, is not a row of its own.

## States

| State | Colour | Meaning |
|---|---|---|
| verified | dark green | A test under a crate's `tests/` checks it against a reference independent of the code under test: a closed-form value, exact arithmetic, values worked by hand, or the independent measure in `test-bodies`. |
| unchecked | pale green | The code exists, but its tests only check rcad against itself: a round trip through rcad's own writer and reader, or agreement with another part of rcad. |
| partial | orange | Part of the planned scope is coded; the rest waits on the open tasks named in the Plan column. |
| broken | red | A test or corpus records wrong answers on purpose, or [enhancements.md](enhancements.md) says it gives wrong results. |
| missing | grey | No code yet. |

## Score

Weights: verified 1, unchecked ½, partial ¼, broken and missing 0. An area's
score is the mean weight of its features, and the overall score is the mean
of the areas, so every area counts the same however many rows it has. A test
in `crates/topology/tests/progress_map.rs` works the score, the treemaps and
badge in `docs/progress/` and each area's word in the README's status table
out from the table below, and fails if any is out of date. In the treemap
each area has the same space and its features share it equally, as in the
score. An area is Works from 85%, Mostly works from
60%, Missing at 0 and Partial otherwise.

Overall score: 67%.

## Features

| Area | Feature | Plan | State | Evidence |
|---|---|---|---|---|
| Geometry | Lines and planes (evaluate, derivatives, normals, boxes, moves) | 4, 6a (Line2) | verified | `crates/geometry/tests/moved_curves.rs:141` |
| Geometry | Circles, arcs and cylinders | 5, 6a (Circle2) | verified | `crates/geometry/tests/shapes/circle.rs:108` |
| Geometry | Ellipses (3D and 2D) | G3 (Ellipse, Ellipse2) | verified | `crates/geometry/tests/shapes/ellipse.rs:141` |
| Geometry | Cone | G5 | verified | `crates/geometry/tests/shapes/cone.rs:332` |
| Geometry | Sphere | G6 | verified | `crates/geometry/tests/shapes/sphere.rs:322` |
| Geometry | Torus | G7 | verified | `crates/geometry/tests/shapes/torus.rs:198` |
| Geometry | Closed-form p-curves (plane, cylinder, cone, sphere, torus) | G4, 6a | unchecked | `crates/geometry/tests/closed_form_pcurve.rs:115` |
| Geometry | Seam placement shared by all periodic surfaces | G8 | verified | `crates/geometry/tests/seams/oracles.rs:12` |
| Geometry | Nearest point on analytic shapes (Line, Circle, Ellipse, Plane, Cylinder) | P5-4 | verified | `crates/geometry/tests/nearest_point.rs:83` |
| B-rep | Halfedge structure and Euler operators (MEV/MEF etc., genus operators) | 6, 7, 8, 9, P4-20 | verified | `crates/topology/tests/box.rs:350` |
| B-rep | validate() and validate_structure(), including vertex coincidence | 10 | verified | `crates/topology/tests/validate.rs:107` |
| B-rep | Free halfedges and body kind | B1, B2, B4, B7 | verified | `crates/topology/tests/free_halfedges.rs:517` |
| B-rep | Remove faces, cap boundary | B3 | verified | `crates/topology/tests/remove_face.rs:533` |
| B-rep | Invert a body | S1 | verified | `crates/topology/tests/invert.rs:121` |
| B-rep | Tolerance per vertex and edge (storage, growth limit, mixed-tolerance checking) | T1, T2 | verified | `crates/topology/tests/mixed_coincidence.rs:297` |
| Exact tests, area, volume | Exact orientation (orient2d, orient3d) | 15, 16 | verified | `crates/numeric/tests/orientation.rs:353` |
| Exact tests, area, volume | Exact vertex coincidence (numeric predicate, validate() and Line::between) | 17, 18 | verified | `crates/numeric/tests/coincidence.rs:193` |
| Exact tests, area, volume | Loop winding check in validate(): straight-sided loops (orient2d at lowest corner) and face sense | 19, 20 | verified | `crates/topology/tests/winding.rs:208` |
| Exact tests, area, volume | Loop winding for arcs, ellipses and splines (signed area with a rounding bound, LoopTooThin) | S8a, S8b, P4-19, S8 | verified | `crates/topology/tests/winding_arcs.rs:225` |
| Exact tests, area, volume | Area of faces, shells and bodies (face_area, shell_area, area) | M1a, M1b | verified | `crates/topology/tests/area.rs:60` |
| Exact tests, area, volume | Volume of shells and bodies (shell_volume, volume), sign for inverted bodies, typed error for open shells and sheets | M1a, M1b | verified | `crates/topology/tests/volume.rs:66` |
| Exact tests, area, volume | Solid faces outward (each shell of a solid has positive volume, in validate_geometry) and a function for each shell's signed volume | S9 | verified | `crates/topology/tests/right_way_out.rs:259` |
| Saving and loading | Geometry records for curves and surfaces (every analytic shape, and p-curves): save constructor inputs, rebuild through constructors, JSON | 11a, 23a, G3, G5, G6, G7 | unchecked | `crates/records/tests/records.rs:535` |
| Saving and loading | Spline records (NurbsCurve, NurbsCurve2, NurbsSurface): bit-for-bit rebuild and JSON round trip | 23a, 28 | unchecked | `crates/records/tests/nurbs.rs:287` |
| Saving and loading | Body records: save and load a body by stable ID (box, cylinder, sheets), kind and free halfedges, collapsed-side markers, JSON fixtures | 11b, 12, 13, B2, B4, P4-19 | unchecked | `crates/topology/tests/examples.rs:95` |
| Saving and loading | Strict load: checking a loaded body in full (winding) when loading | 11b | partial | "Checking loaded records in full" in enhancements.md |
| NURBS | NURBS curve construction and evaluation (de Boor, knot vectors, basis) | 24 | verified | `crates/nurbs/tests/curve.rs:319` |
| NURBS | Curve derivatives (NurbsCurve, impl Curve) and p-curves (NurbsCurve2) | 25 | verified | `crates/nurbs/tests/derivatives.rs:170` |
| NURBS | Knot insertion, splitting and restriction of curves | 26 | verified | `crates/nurbs/tests/insert_knot.rs:60` |
| NURBS | Knot removal within a bound | P4-3 | verified | `crates/nurbs/tests/remove_knot/equal_weights.rs:14` |
| NURBS | Joining curves end to start | P4-2 | verified | `crates/nurbs/tests/join.rs:58` |
| NURBS | NURBS surfaces: construction, evaluation, partial derivatives, normal | 27 | verified | `crates/nurbs/tests/surface/partials.rs:59` |
| NURBS | Surface knot insertion and constant-u/v curves | 28 | verified | `crates/nurbs/tests/surface_operations.rs:192` |
| NURBS | Surface splitting at a parameter and at creases | 21, 28 | unchecked | `crates/nurbs/tests/surface_split.rs:40` |
| NURBS | Measuring G2/G1 mismatch across a surface boundary | 29 | verified | `crates/nurbs/tests/curvature_boundary.rs:164` |
| Fitting | Interpolation through points | 30, 31 | verified | `crates/fit/tests/interpolation.rs:220` |
| Fitting | Least-squares curves, solver, rank and Schoenberg-Whitney checks | 30, 31 | verified | `crates/fit/tests/least_squares.rs:114` |
| Fitting | Curve approximation to a tolerance | 32 | verified | `crates/fit/tests/approximation.rs:96` |
| Fitting | Bound on a fitted curve between its data points | 32 | verified | `crates/fit/tests/sag_bound.rs:35` |
| Fitting | Several curves on shared knots, for lofts | 32 | unchecked | `crates/fit/tests/shared_knots.rs:197` |
| Fitting | P-curve fitted at its edge's parameter, with a bound on the 3D error | S7 | verified | `crates/fit/tests/pcurve_fit.rs:186` |
| Fitting | Surface least squares and approximation to a tolerance | 33 | verified | `crates/fit/tests/grid_surface.rs:110` |
| Fitting | Hard-input corpus: uneven spacing, near-duplicates, near-cusps | 33 | broken | `crates/fit/tests/corpus_hard_inputs.rs:58` |
| Construction | Surfaces from curves: extrude (line→plane, circle→cylinder, spline→spline) | P4-7 | verified | `crates/construct/tests/line.rs:146` |
| Construction | Surfaces of revolution (line → cylinder/plane/cone, arc → sphere/torus, spline → spline) | P4-8, P4-27 | verified | `crates/construct/tests/revolve_circle.rs:440` |
| Construction | Planar profiles (plane finding, creases, holes, orientation, area) | P4-9 | verified | `crates/construct/tests/profile_area.rs:119` |
| Construction | Lofts: compatible sections, ruled surfaces, lining up and splitting sections, lofted surfaces, sharp sections and point ends, end tangent/curvature | P4-10 to P4-15 | verified | `crates/construct/tests/loft.rs:255` |
| Construction | Path frames and swept surfaces to a tolerance | P4-16, P4-17 | verified | `crates/construct/tests/path_frames.rs:211` |
| Construction | Hole operator (genus operator: kill_face_make_handle and make_face_kill_handle) | P4-20 | verified | `crates/topology/tests/genus.rs:562` |
| Construction | Collapsed-side marker (apex and pole sides) and its use in checks and records | P4-18, P4-19 | verified | `crates/topology/tests/collapsed_side_ends.rs:46` |
| Construction | Layered-body builder (kernel crate): solids and sheets from rings of given geometry, with a change report | P4-21 | verified | `crates/kernel/tests/layered_small.rs:362` |
| Construction | Extruded bodies, with holes | P4-22, P4-23 | verified | `crates/kernel/tests/extrude_holes.rs:254` |
| Construction | Revolved bodies and rings, from profiles without holes | P4-24 to P4-27 | verified | `crates/kernel/tests/revolve_cones.rs:147` |
| Construction | Lofted and ruled bodies, with sharp sections and point ends | P4-28, P4-29 | verified | `crates/kernel/tests/loft.rs:413` |
| Construction | Swept bodies | P4-30 | verified | `crates/kernel/tests/sweep.rs:271` |
| Booleans | Boolean contract types: Operation, BooleanOptions, BooleanError, BooleanResult (kernel) | P5-2, P5-74 | verified | `crates/kernel/tests/boolean_refusals.rs:68` |
| Booleans | Union, intersection and subtraction of two solids of planes and cylinders that cross cleanly (`kernel::boolean`) | P5-32 to P5-35, P5-74; P5-36 to P5-43, P5-72 (open) | partial | `crates/kernel/tests/boolean.rs:120`; touching and shared faces are open |
| Booleans | Steps of a boolean (kernel): operand checks and point in a face; inside the crate, face pairs, new vertices and arcs, split edges and faces, point in a solid, choosing and assembling faces, and the check of the result | P5-18, P5-19, P5-21 to P5-30 | verified | `crates/kernel/tests/locate.rs:107`, `crates/kernel/tests/boolean.rs:120` |
| Booleans | Boolean building blocks in other crates: part of a curve, split an edge, two bodies in one, sew/cut edges | P5-3, P5-5 to P5-7 | unchecked | `crates/topology/tests/split_edge.rs:537` |
| Booleans | intersect crate: curve with a plane or cylinder, planes and cylinders with each other, curve with curve on one of them, result types (checker in test support) | P5-11 to P5-17; P5-36 (open) | partial | `crates/intersect/tests/surface_planes.rs:52`; P5-36 open |
| Booleans | Change report (kernel crate): record of what an operation did, checker, and join of two steps | P6-1 | unchecked | `crates/kernel/tests/report_check.rs:140` |
| Feature tree | Feature tree and history | Phase 6 | missing | no code in `crates/` |
| Tessellation | Meshes from bodies | Phase 7 | missing | no code in `crates/` |

## Known gaps

The largest gaps, by area. Smaller limits, each with its options, are in
[enhancements.md](enhancements.md).

- **Booleans.** `kernel::boolean` takes solids of planes and cylinders that
  cross cleanly. It refuses, with a typed error, operands that touch, nearly
  touch or share a face (P5-36 to P5-43), other surfaces, and a result with a
  closed cavity. It may also refuse cylinder walls that cross at a small angle,
  and features within 100 tolerances of each other. A near miss within the
  tolerance can give a result whose volume is off by more than the error
  reported ("Random pairs and chains" in enhancements.md).
- **Construction.** Extruded, revolved, lofted and swept bodies are built.
  Revolved bodies take no holes, and a full turn that would leave a cavity is
  refused. A profile with a hole outside its outer loop, a loft that crosses
  itself and a swept body that meets itself away from a bend are not always
  found.
- **Validation.** Self-crossing loops are not detected, and the geometric check
  samples rather than proves.
- **Saving and loading.** Loading checks structure but not winding ("Checking
  loaded records in full"). Every JSON fixture comes from rcad's own writer.
- **Area and volume.** Far from the origin, the volume of a small revolved body
  whose axis is slightly off its profile's plane can be wrong by more than the
  error reported. So can the volume of a cylinder after an oblique cut: by about
  6e-4 mm³ at 1.6 m, for a radius of 1 mm. On a spline with weights far apart, a
  volume, an area or a profile's area can be returned as `Ok` and be wrong.
- **Fitting.** The hard-input corpus records overshoot and poor fits on very
  uneven, near-duplicate and near-cusp data.
- **Feature tree and tessellation.** Phases 6 and 7 are not started.
