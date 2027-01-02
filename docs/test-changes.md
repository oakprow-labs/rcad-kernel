# Test changes

Why existing tests were changed. Newest last.

## Task 7 — 2026-12-12

`new_body_has_no_entities` in `crates/topology/tests/body.rs` now calls
`Body::new(IdSource::new())`, because a body takes its IDs from a source and
`Body::new()` no longer exists. In `crates/topology/src/body.rs`, the inline
test seed `seed` also takes an `IdSource`, and its callers pass one. These are
signature changes only. `twins_can_share_a_face` gains assertions that every
entity ID in two bodies sharing a source is distinct. No assertion was weakened
or removed.

## Task 10 — 2026-12-12

`check` in `crates/topology/tests/euler.rs` now also calls `Body::validate`, as
the design asks for every sequence of Euler operators. Its own assertions are
unchanged, so each checks the other.

## Fix misleading KVFS and KEV refusals — 2026-12-12

`shell_with_another_loop_is_not_killed` in `crates/topology/src/euler.rs`
expected `ShellHasOtherLoops` for a face with a hole as well as for a shell with
a second face. The first case now expects `FaceHasOtherLoops`; the second expects
`ShellHasOtherFaces`, which replaces `ShellHasOtherLoops`. The assertions about
what is refused are unchanged; only the error named is more accurate.

## Near-coincident corpus range — 2026-12-12

In `crates/topology/tests/degenerate.rs`, the exact coincidence check behind
every case scaled all coordinates by one fixed power of two, so it accepted
only coordinates from about 1e-6 to 1e-4 mm and could not test points far
from the origin. It now finds the scale for each pair of points, and squares
only gaps shorter than the tolerance, so it works across the model's range.
Every recorded answer is unchanged. `the_exact_test_agrees_where_the_kernel_cannot_be_wrong`
gets back the 1e-3 and 1e-7 points the old check could not take, and gains
pairs a kilometre from the origin. No assertion was weakened or removed.

A new boundary test checks that the exact check is strict: exactly at the
tolerance counts as apart. Without it, changing its `<` to `<=` broke no test.

## Orientation at every scale — 2026-12-12

In `crates/numeric/tests/orientation.rs`, the two overflow tests from task 14a
expected `None` for points about 1e154 apart, because squaring their
differences overflowed. The predicates now rescale the differences by a power
of two first, so those points get an answer. The tests are replaced by
`orient2d_answers_at_every_scale` and `orient3d_answers_at_every_scale`, which
check the sign from 1e300 down to the smallest subnormal, and by two tests that
expect `None` only where a difference itself overflows, with a case on each
side of that limit. A new test records that a sliver spanning the whole range
can still read as flat. The answer changed from `None` to the correct sign; no
assertion was weakened.

## Stale header in body tests — 2026-12-12

The module comment of `crates/topology/tests/body.rs` said the Euler
operators did not exist yet. It now points to the files that test bodies built
with them. Only the comment changed; no test did.

## Overflowing circle box — 2026-12-12

`overflowing_box_is_an_error` in `crates/geometry/tests/shapes/circle.rs` now
expects `GeometryError::Overflow` instead of `NonFiniteBoundingBox`. A circle's
or cylinder's box that overflowed reported a non-finite corner, while a line's
or plane's, built through `evaluate`, reported `Overflow`. All four now report
`Overflow`, as `evaluate` does. The test still requires the same input to
fail; only the error named changed.

## Exact orientation — 2026-12-12

Task 16 made `orient2d` and `orient3d` exact, so tests that recorded wrong
`f64` answers now expect the true ones. No assertion was weakened.

- `crates/numeric/tests/degenerate.rs`:
  - Every case now asserts its hand-derived `exact` sign. The phase 1
    answers stay in comments.
  - The sweep tables are now diagonal.
  - Renamed to match the new answers:
    - `just_off_a_line_reads_as_on_it` → `just_off_a_line_is_off_it`;
    - `rotating_the_points_changes_the_answer` →
      `rotating_the_points_keeps_the_answer`;
    - `just_above_a_plane_reads_as_below` → `just_above_a_plane_is_above_it`;
    - `just_below_a_plane_reads_as_on_it` → `just_below_a_plane_is_below_it`;
    - `on_a_plane_reads_as_off_it` → `on_a_plane_is_on_it`.
- `crates/numeric/tests/orientation.rs`:
  - `orient2d_has_no_answer_when_a_difference_overflows` and its 3D twin
    expected `None` where a difference overflowed. They are now
    `..._answers_when_a_difference_overflows` and expect the true sign, as
    the plan requires: `None` only for non-finite input.
  - `a_sliver_spanning_the_whole_range_can_read_as_flat` recorded a
    documented limit. Now `a_sliver_spanning_the_whole_range_is_not_flat`,
    expecting the true positive sign.
  - The module comment now describes exact predicates.

## Exact coincidence — 2026-12-12

Phase 1 decided coincidence by computing the distance in `f64`. Tasks 17 and 18 decide it exactly, which plan.md asks for, so the near-coincident corpus now expects the exact answers:
- `crates/topology/tests/degenerate.rs`:
  - The `phase1` answers are now `kernel` answers, which equal `exact` in every case.
  - `the_exact_test_is_strict_at_the_tolerance`: one ulp inside a 3-4-5 triangle with tolerance 5 is now refused by `Line::between`. Before, it was made.
  - `just_under_the_tolerance_reads_as_apart` → `just_under_the_tolerance_is_coincident`: (6e-6, 8e-6) is coincident with the origin, so `Line::between` now fails.
  - `a_valid_body_is_rejected_as_not_transitive` → `the_three_four_five_body_validates`: the body now validates, as plan.md task 18 says it should. The transitivity check itself is still tested in `tests/validate.rs`.
  - `near_coincident_sweep`: the table is now `[[40, 0], [0, 41]]`. The one misread case is gone.

## Loop winding — 2026-12-12

`validate()` now checks each loop's winding, which the sheets and half-built bodies in existing tests got wrong. No assertion was weakened or removed: where a test checked a body, it still checks the same body for the same faults. Changes, by cause:

**A. Two-sided sheets had both faces with sense `true`.** One face of a one-plane sheet winds clockwise, so its sense must be `false`. The sheet's back face is now set with `set_face_sense(back, false)` in:
- `crates/topology/examples/shared/bodies.rs`, `square_sheet`, which `tests/examples.rs` builds and compares with the fixtures (3 tests: `building_each_body_gives_its_fixture`, `every_fixture_loads_validates_and_has_its_counts`, `splitting_the_sheet_adds_one_edge_and_one_face`);
- the fixtures `examples/data/square_sheet.json` and `square_sheet_split.json`, regenerated with the `make_bodies` and `modify` examples. The only content added is `"same_sense": false` on the back face (the split fixture has two such faces, since splitting keeps the sense);
- the usage.md example (a doctest).

**B. Bodies part-built with the Euler operators have no winding to judge** (spurs have no area, and the box test's spurs carry p-curves of other faces). They now call `validate_structure()`, which does everything `validate()` did before, so each asserts exactly what it asserted before. `validate()` stays for finished bodies. Changed calls:
- `tests/euler.rs`: the `check` helper (every Euler test, 40 tests);
- `tests/box.rs` and `tests/cylinder.rs`: the `check` helper, which runs after every step; the finished box and cylinder are also checked with `validate()` in new tests, `a_box_winds_outward` and `a_cylinder_winds_outward`;
- `tests/validate.rs`: `empty_body_is_valid`, `check_valid` (the cube tests, which use one plane for every face) and `every_step_of_building_a_cube_validates`;
- `src/validate.rs`, inline tests: 7 call sites;
- `tests/records.rs`: 3 call sites (`sample_and_removed`, loading, and the JSON test), which build and reload a body of one plane;
- the README example, a body of one edge (a doctest).

**C. Loading checks structure only.** `Body::from_record` now calls `validate_structure`, so that a record from before faces had a sense (every sense `true`) still loads, and a record may hold a part-built body. Behaviour for every existing record and fixture is the same.

## Shape checks — 2026-12-12

The contract checks moved from `crates/geometry/tests/shapes/contract.rs` to
the unpublished `crates/shape-checks` crate, and now scale their step and limit
to the shape and check each smooth piece on its own. Every test that called
them (`circle`, `cylinder`, `line`, `plane`, `curve2`, `fixtures`, `frame`
modules of `tests/shapes`) now imports from `shape_checks`; no test body
changed and none was removed. What changed is how strict the shared checks are:

- **Finite-difference limit.** Was a fixed `1e-6` (step `1e-5`) for every
  shape. Now each sample has its own limit, 16 times a bound on rounding plus
  measured truncation, with the step `1e-5` of the piece's parameter length.
  For the shapes in these tests (size 1 to 30 mm) that is roughly `1e-9` or
  less, a hundred or more times below the old `1e-6`, so every existing check
  is stricter, not weaker. For a shape
  much smaller than a millimetre the old limit was looser than the shape; for
  one of 1e4 mm it was tighter than rounding allows.
- **Denormals.** The `Cone` fixture failed at `v = 5e-324`, where the old
  absolute limit hid that `-0.0` and `5e-324` differ. The limit now includes
  `f64::MIN_POSITIVE / step`, an absolute floor for values that underflow.
- **Bounding-box padding.** Was a fixed `1e-12`. Now `max(1e-12, 8 eps * the
  largest coordinate)`: identical for every shape in these tests (the largest
  coordinate is under 5e2), larger only for shapes beyond ~5e2 mm, which only the new
  size tests have, where rounding of one ulp already exceeds `1e-12`.
- **Orders compared.** Each derivative was compared against a difference of
  the maximum-order call's lower derivative; it is now compared, at every order
  that returns it, against a difference of the derivative one order below,
  asked for at exactly that order. Same set of comparisons, with each
  difference computed once per sample instead of once per order.
- **Added checks.** Breaks must be ascending and inside the domain; the shape
  must be continuous at each break; `derivatives` at a break must equal the
  `After` limit. All shapes in these tests are smooth, so these are vacuous for
  them and are exercised by the spline tests in `crates/shape-checks`.

New tests: `meets_the_curve_contract_at_any_size` (circle, line),
`meets_the_surface_contract_at_any_size` (cylinder, plane) in the geometry
shape tests, and `crates/shape-checks/tests/splines.rs`.

## Subnormal weights in point evaluation — 2026-12-12

Two tests asserted the fault that is now fixed, `point_at` giving `Overflow`
for weights of 5e-324. `weights_so_small_their_sum_underflows_give_an_error`
in `crates/nurbs/tests/curve.rs` is renamed
`the_smallest_weights_give_the_same_curve_as_any_equal_weights` and expects
the line's points (equal weights are a uniform scale) and the exact ends.
`a_weight_sum_that_underflows_is_a_geometry_overflow` in
`crates/nurbs/tests/derivatives.rs` is renamed
`a_weight_sum_that_would_underflow_still_gives_the_point_and_derivatives` and
expects the point and derivatives of the same line. Its `derivatives` call
returned `Overflow` only because the point failed first. No other assertion
changed.

## Derivatives for weights of any spread — 2026-12-12

`derivatives_are_right_or_refused_when_the_weights_at_u_are_negligible` in
`crates/nurbs/tests/uneven_weights.rs` is renamed
`derivatives_are_right_when_the_weights_at_u_are_negligible`. It expected
`Overflow` for four sets of weights whose derivative is exactly 6, and now
expects 6 to the same 1e-12. Nothing it checked before is checked less.

## Records crate — 2026-12-12

The records moved to the `records` crate, and shapes no longer have `record()`; `records` finds a shape's record by downcasting through `as_any()`. The JSON fixtures in `crates/topology/examples/data/` are byte for byte the same, regenerated with the `make_bodies` and `modify` examples. No assertion was weakened or removed. Changes, by cause:

**A. Moved from `crates/geometry/tests/records.rs` to `crates/records/tests/records.rs`.** The file moved as a whole, with its imports now from `records` and each `shape.record()` now `XRecord::of(&shape)`. Same inputs, same assertions:
- `a_line_rebuilds_from_its_record`, `an_arc_in_a_tilted_frame_rebuilds_from_its_record`, `a_plane_rebuilds_from_its_record`, `a_full_cylinder_rebuilds_from_its_record`;
- `a_parameter_space_line_rebuilds_exactly`, `a_parameter_space_circle_rebuilds_exactly_either_way_round` (the rebuilt shape's record is read with `Curve2Record::of(&*rebuilt)`);
- `a_shape_without_a_record_has_none` (`CurveRecord::of(&Unrecorded) == None`; the test shape gains `as_any`);
- `a_record_breaking_a_constructor_rule_is_refused`, `a_line_record_as_short_as_the_tolerance_is_accepted`, `a_surface_record_breaking_a_constructor_rule_is_refused`, `a_parameter_space_record_breaking_a_constructor_rule_is_refused`;
- `json::every_kind_of_record_survives_json_exactly`, `json::a_record_names_its_kind`.

New tests in the same file: `a_surface_or_p_curve_without_a_record_has_none`, `a_shape_behind_a_trait_object_is_recognised`, `a_record_of_a_shape_names_what_built_it`.

**B. Test shapes gain `as_any`.** Every test implementor of `Curve`, `Curve2` or `Surface` adds `fn as_any(&self) -> &dyn Any { self }`, which the trait now requires: `Poly`, `Poly2` and `Corner` in `geometry/tests/tangent.rs`; `Kinked` in `geometry/tests/breaks.rs`; `Pinch` in `geometry/tests/undefined_normal.rs`; `Helix` and `Cone` in `geometry/tests/shapes/fixtures.rs`; `Unrecorded` in `topology/tests/records.rs`. No test body changed.

**C. `Flat` in `crates/geometry/tests/shapes/curve2.rs` owns its curve.** It held `&dyn Curve2`, which is not `'static` and so cannot give `as_any`. It is now `Flat<T>(T)`, built with `Flat(l)` and `Flat(c)` (both `Copy`). `line_and_circle_meet_the_curve_contract` checks the same curves the same way.

**D. `Segment2` in `crates/topology/tests/winding.rs` presents a `Line2`.** `validate()` used to ask a p-curve's own `record()` whether it is straight, and `Segment2` said it was. It now asks `records`, which knows only the types it downcasts to, so `Segment2::as_any` returns a stand-in `Line2` (unit velocity for a zero-length segment, which a `Line2` cannot have). Evaluation, and so every assertion, is unchanged; all 20 winding tests pass as before.

**E. Imports and calls.** `topology/tests/cylinder.rs` (`CurveRecord::of(edge.curve())` for `edge.curve().record()`), `topology/tests/records.rs` (`SurfaceRecord` imported from `records`) and `topology/examples/shared/split.rs` (`SurfaceRecord::of`). Same checks.

**F. Test shapes in `nurbs` and `shape-checks`.** `Spline` and `Extrusion` in `shape-checks/tests/splines.rs` add the same `as_any` as in B. `Wrong` and `WrongSurface` in `shape-checks/tests/splines.rs`, and `Flat` and `Unbroken` in `nurbs/tests/contract.rs`, borrow the shape they wrap, so they cannot return `self` and return `&()`, which `records` does not know. None of these tests reads a record from them. No test body changed.

## One-sided partials at a domain start — 2026-12-13

`check_surface_breaks` in `crates/shape-checks` asked for the side before a point
in both parameters, also where one of them was at the start of its domain. The
`Surface` trait refuses that side there, so every correct surface with breaks
failed the check. It now asks for the side after in that case.

The bug went unnoticed because the one test surface with breaks, `Extrusion` in
`crates/shape-checks/tests/splines.rs`, ignored its `v` side. It now refuses a side
that leaves the domain in either parameter, as the trait requires, and fails with
the old check. No assertion changed.

## A halfedge may have no face (B1) — 2026-12-13

`HalfEdge::parent_loop()` and `pcurve()` now return `Option`, and the loop and
p-curve are one private field, `side`. Every edit below only follows that. No
case, expected value or assertion was removed or weakened.

**A. `.unwrap()` added.** Every halfedge in these bodies is on a face, so a
`None` would fail the test. `topology/tests/box.rs` (`pcurve()`),
`topology/tests/cylinder.rs` (`pcurve()` five times, `parent_loop()` once),
`topology/tests/winding.rs` (`parent_loop()`), `topology/tests/euler.rs` (two
`pcurve()`, one `parent_loop()`), `test-bodies/tests/measure/mod.rs` (`parent_loop()` once,
`pcurve()` four times), and the inline tests in `topology/src/body.rs` (three reads),
`euler.rs` (one read) and `validate.rs` (three reads). rustfmt reflowed
some of the lines.

**B. Compared as an `Option`.** `topology/tests/euler.rs` now asserts
`parent == Some(bound)` where it compared the handle, and compares
`Some(loop_of(..))` with `h.parent_loop()`; `body.rs` compares with
`Some(outer)`. Same checks, no weaker.

**C. Same text, new output.** Two strings in `topology/tests/euler.rs` print
`parent_loop()` with `{:?}`, so they now show `Some(..)`. They are compared only
with each other. The inline `state()` in `euler.rs` does the same.

**D. Inline tests that used the private fields.** The two `HalfEdge` literals in
`topology/src/body.rs` use `side: HalfEdgeSide::OnFace { .. }`. Four writes in
`validate.rs` use `set_loop(..).unwrap()`.

**E. Code that tests are built on.** `topology/examples/shared/bodies.rs` takes
`parent_loop()` with `.ok_or("the back of the sheet has no face")?`, and
`test-bodies/src/blind_hole.rs` with `.ok_or(TopologyError::FreeHalfEdge)?`.

## A surface test that pinned `Overflow` — 2026-12-13

`weights_over_2_to_the_100_apart_are_an_error` in `crates/nurbs/tests/surface/partials.rs` (added in PR #121) checked that `derivatives` and `normal` return `Overflow` where the weights that act are more than 2^100 apart, and that `evaluate` still works. That `Overflow` was a stopgap of PR #121: an error, rather than a wrong number, until the retry in wide numbers existed. It exists now, so the test is replaced by `a_huge_weight_with_no_influence_does_not_matter`. It keeps the two cases at the limit and above it, drops the three assertions of `Overflow`, and checks the right partials there instead, adding the case just under the limit and cases with weights `f64::MAX` against 5e-324. Nothing was loosened: what was an error is compared with an exact value.

## The example in `fit`'s crate docs — 2026-12-13

PR #118 extended the example at the top of `crates/fit/src/lib.rs` to show
interpolation, and did not say so here. It now has five points where it had
three, and its expected parameters changed with them, from `[0, 1/3, 1]` to
`[0, 1/6, 1/2, 2/3, 1]`. Nothing was loosened: `crates/fit/tests/parameters.rs`
still checks the old values.

## Task 28, first PR — 2026-12-13

The three record builders return `RecordError`. In `crates/records/tests/records.rs`
each expected `GeometryError` is wrapped in `RecordError::Geometry(..)`, and
`error_of` unwraps it. In `crates/topology/tests/records.rs`,
`geometry_its_constructor_refuses_is_refused` expects
`LoadError::Geometry(RecordError::Geometry(..))`. No expected value changed.

## Rows at equal parameters in a least-squares fit — 2026-12-13

`rows_at_an_equal_parameter_are_averaged` in `crates/fit/tests/least_squares.rs`
is now `every_row_at_an_equal_parameter_counts`. The old name was wrong in
general: three rows at one parameter weigh three times as much as one. Its case
has one parameter for each control point, where both readings give the same
answer. It is kept unchanged, and a second case is added where they differ.

## Task 28, the surface record — 2026-12-13

`SurfaceRecord` has a new variant, `NurbsSurface`. No assertion or expected value changed.

## The timing test of the coincidence check — 2026-12-13

`a_cluster_of_distinct_vertices_validates_in_quadratic_time` in
`crates/topology/tests/coincidence.rs` failed once in CI, on 32-bit Linux in
PR #139, which does not touch `topology`. It doubled the vertices and allowed less
than 6 times the time, where quadratic growth gives 4 and cubic 8; the run gave
6.4. It now takes 4 times the vertices and allows less than 32 times the time,
where quadratic growth gives 16 and cubic 64, and it times the two sizes in turns.
Measured in debug and release: 14 for the code, and 63 to 65 for the cubic check it
guards against, so the test still catches that and has more room for noise.

## Error order of the surface fits — 2026-12-13

`errors_come_in_the_documented_order` in `crates/fit/tests/surface_approximation.rs`
and in `crates/fit/tests/grid_surface.rs` gain cases where two faults meet: two bad
degrees, a wrong count where a direction also has too few, a parameter that is both
infinite and out of order, and two rows that are not finite. A deliberate fault in
each of those orders passed before. No assertion was removed or changed.

## Sharing the arc box code of `Circle` — 2026-12-13

No test changed. `Circle`'s box code moved to a function that the ellipses use
too, and the `Circle` tests pass unchanged.

## Ellipse in the shared tests — 2026-12-13

`builds` in `crates/geometry/tests/shapes/angle_bound.rs` returns one more
result, for `Ellipse`, so its expected arrays grow from three to four entries.
The lists of shapes in `crates/geometry/tests/breaks.rs` and
`crates/geometry/tests/tangent.rs`, the overflow cases in
`crates/geometry/tests/shapes/overflow.rs` gain `Ellipse`, as do the imports of
`crates/records/tests/records.rs`. No assertion
was removed or weakened.

## Ellipse2 in the shared tests — 2026-12-13

`builds` in `crates/geometry/tests/shapes/angle_bound.rs` returns one more
result, for `Ellipse2`, so its expected arrays grow from four to five entries.
`Flat` and `check_pcurve` in `crates/geometry/tests/shapes/curve2.rs` become
`pub(crate)`, for the new `ellipse2.rs`. `Curve2Record::build` takes a tolerance,
so the calls to it in `crates/records/tests/records.rs` and
`crates/records/tests/nurbs.rs` pass one (in `nurbs.rs` its test helper's
`_tolerance` argument is now used). The lists of shapes in
`crates/geometry/tests/breaks.rs` and the overflow cases gain `Ellipse2`.
No assertion was removed or weakened.

## Free halfedges in records (B2) — 2026-12-13

`HalfEdgeRecord`'s `parent_loop` and `pcurve` are now `Option`.

- **Unwrapped or compared as `Option`.** Every halfedge in these bodies is on
  a face, so `None` would fail the test: `crates/topology/tests/nurbs_records.rs` (two unwraps in
  `a_body_with_spline_geometry_saves_and_loads`, one in
  `a_bad_weight_in_a_p_curve_is_refused`).
- **Expectation changed**, in the inline tests of `crates/topology/src/record.rs`.
  `a_body_with_a_free_halfedge_has_no_record` is now
  `the_record_of_a_free_halfedge_has_no_loop_and_no_pcurve`: `record()` of a
  body with a free halfedge was `Err(FreeHalfEdge)`, which B1 said B2 would
  lift, and is now a record in which that halfedge has no loop and no p-curve
  and its twin still has both. `a_free_halfedge_is_reported_before_other_faults_on_it`
  is now `a_free_halfedge_with_a_dangling_edge_is_reported_as_stale`: a free
  halfedge is no longer refused, so its dangling edge is reported, as
  `StaleHandle`.

No other assertion was removed or weakened.

## Rules for free halfedges (B2) — 2026-12-13

In the inline tests of `crates/topology/src/validate.rs`,
`a_cycle_of_free_halfedges_is_refused_for_now` is now
`a_cycle_of_free_halfedges_is_accepted`. B1 refused any free halfedge with
`LoopNotClosed` and said that rules for free halfedges would replace that
expectation. A closed cycle with the count right now passes, so the test
expects no fault. The comments "Inline because the public API cannot make a
free halfedge" in `entities.rs` and `record.rs` now say that the
tests free a halfedge by hand. No other assertion was removed or weakened.

## The `axis_distance` tests of `Torus` (G7 part 1) — 2026-12-13

PRs #181 to #189 (P4-16, P4-8, P4-9 and G7 parts 1 to 3) changed no test that
was on `main`: the only edit to an existing test file is three added `mod` lines
in `crates/geometry/tests/shapes/main.rs`. One test changed inside its own PR
(#187), after it was first committed and before it was merged:
`axis_distance_answers_at_both_ends_of_the_v_domain` and
`axis_distance_is_refused_just_outside_the_v_domain` in
`crates/geometry/tests/shapes/torus_new.rs` built a torus with major radius 1,
minor radius 2 and `v` in `[1.5, 2.5]`. That patch passes through the axis
(the distance from it is `1 + 2 cos v`, about -0.6 at `v = 2.5`), so
`Torus::new` rightly refused it and the tests' `unwrap()` failed. The domain is
now `[-1.0, 1.0]` and the middle value `0.0`, an outer patch that stays off the
axis. The assertions are the same, and the refusal of a torus that reaches its
axis is pinned by its own tests.

## A body on a sphere is now saved (G6 part 2) — 2026-12-25

`a_body_on_an_analytic_sphere_is_still_not_saved` in
`crates/topology/tests/collapsed_side_records.rs` expected
`TopologyError::NoGeometryRecord` for the three bodies on a `Sphere`. G6 part 2
adds `SurfaceRecord::Sphere`, so that expectation can no longer hold. The test
is now `a_body_on_an_analytic_sphere_is_saved_and_comes_back`: every sound body
is saved, and loads back with its markers and a clean `validate` and
`validate_geometry`, which is stronger than the old assertion. A body on a
surface with no record is still refused, by `a_path_without_a_record_cannot_be_saved`
in the same file and the `Unrecorded` tests in `crates/topology/tests/records.rs`.

## Path frames at the step limit — 2026-12-13

In `crates/construct/tests/path_frames_boundaries.rs`, the comment in
`a_path_that_needs_more_steps_than_the_limit_is_refused` said that no path can
be built to land exactly on `MAX_STEPS` steps, so only the refusal was tested.
That was wrong: a line cut by breaks into `MAX_STEPS / INITIAL_STEPS_PER_PIECE`
pieces takes exactly the initial steps on each, so exactly `MAX_STEPS`. The
comment now points to the new test
`exactly_max_steps_is_accepted_and_one_piece_more_is_refused`, which does that.
Only the comment changed; no assertion was removed or weakened.

## One test binary per crate — 2026-12-13

Every crate's integration tests now build as one test binary: the crate's
`Cargo.toml` sets `autotests = false` and names `tests/main.rs` as its only
`[[test]]`, and `tests/main.rs` declares each former test file as a module
(`mod circle;`, `#[path = "shapes/main.rs"] mod shapes;` for a former
directory binary, `mod r#box;` for `topology/tests/box.rs`). No test body,
assertion, expected value or test name changed; the full path of each test is
now its former binary's name followed by its former path, for example
`construct_tests` `circle::a_circle_seen_as_a_line_is_refused_as_its_spline_is`
instead of `circle` `a_circle_seen_as_a_line_is_refused_as_its_spline_is`.
Under nextest the topology `box` tests show as `r#box::...`.

Only wiring lines changed in the existing files:

- Helpers that several files included are declared once in `tests/main.rs`,
  and each file's `mod common;` / `mod support;` / `mod arcs;` /
  `mod measure;` / `#[path = ...] mod bodies;` / `#[path = ...] mod corpus;`
  became `use crate::common;` and so on (construct, fit, nurbs, test-bodies,
  step). The two `#[path = "profile_support/mod.rs"] mod support;` lines in
  construct became `use crate::profile_support as support;`.
- In the former directory binaries (`geometry/tests/shapes`,
  `nurbs/tests/remove_knot`, `nurbs/tests/surface`), `use crate::...` became
  `use super::...`, since their `main.rs` is no longer the crate root.
- `nurbs/tests/remove_knot/extremes.rs` names `crate::fixtures::change` in a
  test body. Rather than edit the body, `remove_knot/main.rs` makes
  `fixtures` `pub` and `nurbs/tests/main.rs` re-exports it as
  `use remove_knot::fixtures;`.

Under plain `cargo test` the tests of a crate now share one process.
`many_vertices_at_one_point_validate_quickly` and the other timing tests in
`topology/tests/coincidence.rs` measure wall time, so they now run beside
more tests at once; under nextest, which CI uses, each test still runs in its
own process.

## Curve mocks and G1, `Curve::moved` — 2026-12-13

`Curve` has a new required method, `moved`. Each of the twelve test types that implement `Curve` gains
a body of `unimplemented!("not moved in this test")`, since none of their tests moves a shape. No
assertion or expected value changed. The types:

- `Kinked` in `crates/geometry/tests/breaks.rs`
- `Flat<T>` in `crates/geometry/tests/shapes/curve2.rs`
- `Helix` in `crates/geometry/tests/shapes/fixtures.rs`
- `Poly` and `Corner` in `crates/geometry/tests/tangent.rs`
- `Flat` and `Unbroken` in `crates/nurbs/tests/contract.rs`
- `Stall` in `crates/nurbs/tests/creases.rs`
- `Unrecorded` in `crates/records/tests/records.rs`
- `Spline` and `Wrong` in `crates/shape-checks/tests/splines.rs`

Bringing the branch up to date with `gpullela/dev` added nine more test types that implement `Curve`
in construct's tests, which landed on dev while `moved` was in review. Each gains the same
`unimplemented!("not moved in this test")` body, and no assertion or expected value changed:

- `Helix` in `crates/construct/tests/frames_pointwise.rs`
- `Parabola` and `Cusp` in `crates/construct/tests/frames_pointwise_boundaries.rs`
- `Fake` in `crates/construct/tests/frames_pointwise_thresholds.rs`
- `Helix` in `crates/construct/tests/path_frames.rs`
- `Helix`, `Fragile`, `Cracked` and `Cut` in `crates/construct/tests/path_frames_boundaries.rs`

A later update from `gpullela/dev` (2026-12-15) added two more, which get the same body, with no
assertion or expected value changed:

- `Helix` in `crates/construct/tests/sweep.rs`
- `Unknown` in `crates/geometry/tests/closed_form_pcurve.rs`

## Operators at a boundary (B3) — 2026-12-13

In `crates/topology/tests/euler.rs`, the helper `check` and the test
`random_sequences_of_all_operators_keep_every_invariant` change:

- **`check`** counted `V - E + F - (L - F) - 2S = 0` and expected every
  halfedge to be reached from a loop. It now finds the cycles of free
  halfedges by walking `next`, asserting that each is closed, free throughout,
  beside faces, and has at most one free halfedge at a vertex. It checks
  `V - E + F + B - (L - F) - 2S = 0`, and counts the free halfedges with the
  ones it reaches. A body with no free halfedge has `B = 0` and gets the same
  checks as before.
- **The chains** gain operator 6, `remove_face` on a random face, with its
  result predicted from the rules in the test, and operator 7, `cap_boundary`
  on a random halfedge, with one call in four on a free halfedge given the
  wrong number of p-curves. The operator is now drawn from 8, not 6, so every
  seed runs a different sequence than before. There are 60 seeds, up from 40,
  so that each new operator succeeds more than 50 times. The existing
  assertion that every operator succeeds more than 50 times now covers all 8.
- **The existing operators** now expect `FreeHalfEdge` where the corner or
  halfedge they name is free. Before B3 no halfedge could be free, so the case
  did not arise. MEV from a free corner is now expected to be refused; before,
  every MEV succeeded.
- **Added:** after every refusal the body is compared with a snapshot taken
  before the call. Before teardown, every free cycle is capped, so the
  teardown runs as before.

No assertion was removed or weakened.

## The genus operator (P4-20) — 2026-12-13

In `crates/topology/tests/euler.rs`, the helpers `check`, `check_fans`, `add`
and `join`, and the test `random_sequences_of_all_operators_keep_every_invariant`,
change:

- **`check` and `check_fans`** counted `V - E + F + B - (L - F) - 2S = 0`, with
  no handle possible. Each is now a one-line call of `check_genus` and
  `check_fans_genus`, which take the genus `G` and count
  `V - E + F + B - (L - F) - 2(S - G) = 0`. `check(body)` is `check_genus(body, 0)`
  and `check_fans(body)` is `check_fans_genus(body, 0)`, so every existing
  caller asserts exactly what it did. `add` and `join` are likewise
  `add_genus` and `join_genus` with the genus 0.
- **The chains** gain operator 8, `kill_face_make_handle` on a random halfedge
  and face (half the calls naming a face of the halfedge's own shell, one call
  in three with p-curves of the wrong number), and operator 9,
  `make_face_kill_handle` on a random halfedge (half the calls on a hole). The
  result of each is predicted in the test from the rules, with its own walk of
  the faces for `ShellWouldSplit`. The chain tracks the genus it has built and
  passes it to `check_fans_genus` after every call. The operator is now drawn
  from 10, not 8, so every seed runs a different sequence than before. There
  are 200 seeds, up from 60, so that each of the four newest operators
  succeeds more than 50 times. The existing assertion that every operator
  succeeds more than 50 times now covers all 10.
- **Teardown** takes every handle back before the old teardown runs: by
  `make_face_kill_handle` on any hole the test predicts it accepts, by joining
  a hole that none accepts, and, when no hole is left and the genus is above 0,
  by merging faces and by `kill_edge_make_hole` on an edge with both sides in
  one loop. The tracked genus must reach 0, and then the old teardown runs
  unchanged.

No assertion was removed or weakened.

## Body kind (B4) — 2026-12-13

- **`crates/topology/tests/free_halfedges.rs`**: `Table::record` gains
  `kind: BodyKind::Solid` in its `BodyRecord`, because the record has a new
  field. No assertion changed.
- **`crates/topology/tests/invert_free.rs`** (from dev, met in the merge of
  dev into this branch): `Table::record` gains `kind: BodyKind::Solid` in its
  `BodyRecord` for the same reason. No assertion changed.
- **`crates/topology/tests/remove_face.rs`**: three asserts said that an open
  box or an open cylinder passes `validate()` (the size sweep in
  `size_does_not_matter_and_neither_does_the_length_of_a_loop`, and the two in
  `an_open_box_and_an_open_cylinder_still_validate`). A body made by
  `remove_face` is a solid, and `validate()` now fails on a solid with a free
  edge. Each now goes through a helper that asserts the body is a solid, that
  `validate()` fails with `Fault::FreeEdgeOnSolid` on an edge of the free
  cycle, and that after `set_kind(Sheet)` `validate()` is `Ok`. The old `Ok` is
  still asserted, for a sheet, so nothing is weakened. The comment above the
  second test says so too.

## Tolerance on vertices and edges (T1) — 2026-12-13

- **`crates/topology/tests/free_halfedges.rs`, `body_kind.rs` and
  `body_kind_boundaries.rs`, `invert_free.rs`**: each `VertexRecord` and `EdgeRecord` literal
  gains `tolerance: None`, because the records have a new field. No assertion
  changed.

## Growth limit on stored tolerances (T2, part 1) — 2026-12-13

`validate_structure()` now refuses a stored tolerance above 10 times the
session's, so `from_record` does too. T1's tests that loaded or validated
values above 10 times the default 1e-5 (that is, above 1e-4) changed. Each
value that was loaded now either stays at or below 1e-4, or is expected to
fail with `Fault::ToleranceTooLoose`. The setters keep no limit, so every
setter and JSON-only assertion is as it was.

- **`crates/topology/tests/entity_tolerance.rs`**
  - `a_value_put_in_a_record_is_stored_on_the_entity`: the stored values 4e-4
    and 6e-4 are now 4e-5 and 6e-5, which load. Same assertion.
  - `values_at_the_ends_of_the_range_survive_a_record_round_trip_bit_for_bit`:
    the values up to 1e-4 load and round trip as before. 1.0,
    `f64::MAX.next_down()` and `f64::MAX` still reach the record bit for bit,
    and loading them is now expected to fail with
    `LoadError::Invalid(ToleranceTooLoose)` at the first vertex. The check that
    the loaded body equals the saved one is for the values that load.
  - The module comment about the values stored for validation tests is
    unchanged: they are still below 1e-5.
- **`crates/topology/tests/entity_tolerance_boundaries.rs`**
  - `a_box_with_the_largest_values_still_validates` is renamed
    `a_box_with_the_largest_values_is_refused_by_validate`: the box with
    `f64::MAX` on every entity now fails with `ToleranceTooLoose` at the first
    vertex, where it used to pass.
  - `values_round_trip_through_a_body` and
    `values_round_trip_through_the_setters` use the new `load_values()`, which
    is `trip_values()` with the top value, `f64::MAX`, replaced by `prev(1e-4)`,
    so the record loads; so does `with_values()`, which
    `a_successful_load_advances_the_ids_past_the_record` and the JSON
    whole-body test load. `trip_values()` itself is kept for the JSON test that
    does not load.
  - `from_record_accepts_the_ends_of_the_range` loads 5e-324 and 1e-4 as before
    and expects `f64::MAX` on a vertex, and on an edge, to fail with
    `LoadError::Invalid(ToleranceTooLoose)` at a vertex and an edge.
  - The three tests behind the `serde` feature that load what they write also
    changed, which `cargo test --workspace` without it does not show.
    `a_body_with_values_writes_one_key_for_each_in_pretty_json_too` and
    `a_fixture_with_values_added_writes_them_last_in_each_object` (in
    `entity_tolerance.rs`) store 5e-5 on the edge, not 2e-4, so the file's text
    is `0.00005` where it was `0.0002`; the vertex's 1e-4 is the limit and
    stays. `the_smallest_number_json_can_spell_parses_and_loads` (in
    `entity_tolerance_boundaries.rs`) loads 5e-324 and 4.9e-324 as before, and
    for the largest number, `1.7976931348623157e308`, still checks that it
    parses to `f64::MAX`, and now expects the load to fail with
    `ToleranceTooLoose`.
  - The module comment and a comment in `the_top_of_the_range_is_accepted` (a
    setter test, otherwise unchanged) no longer say there is no growth limit
    anywhere: the setters have none, `from_record` has one.

No assertion was removed. Those that expected a load of a value above 1e-4 to
succeed are the ones now expecting `ToleranceTooLoose`.

## P4-11, lining up sections — 2026-12-14

`line_up_counts::square_closing_at`, the fixture of the closing-distance
boundary tests, now has side 4, not 2. The test
`a_closing_distance_one_ulp_under_the_linear_tolerance_is_closed` failed at
`linear = 0.5`: the section's area (3.5) is below `perimeter * linear` (about
4.28), so the pair was refused with `NoOrientation`, as the documented rule
says, before the closure was ever compared. The code is right and the fixture
was wrong: it had enough area only for the smaller tolerances. With side 4 the
area (15) is above `perimeter * linear` (about 8.27) at every tolerance in
`LINEARS`. No assertion was changed or weakened; the closing distances, the
tolerances and the expected errors are the same.

`LineUpOptions`, `LinedUp`, `SectionChange` and `StartMove` are now
`#[non_exhaustive]` (owner's decision, 2026-12-14), so the tests, which are an
external crate, can no longer build them with struct literals or match
`StartMove` without a wildcard arm. Touched, with no assertion weakened and no
expected value changed:

- `LineUpOptions { as_given: true }` is now
  `LineUpOptions::default().with_as_given(true)` in `common/section_limits.rs`,
  `line_up_closed.rs`, `line_up_smooth.rs` and `line_up_properties.rs`.
- Every `SectionChange { turned, start }` literal used as an expected value is
  now `SectionChange::new(turned, start)`, with the same two values, in
  `common/section_limits.rs`, `line_up_closed.rs`, `line_up_closed_boundaries.rs`,
  `line_up_counts.rs`, `line_up_open.rs`, `line_up_properties.rs`,
  `line_up_smooth.rs` and `line_up_smooth_boundaries.rs`.
- `line_up_properties.rs`: the `StartMove::Parameter(_) => unreachable!()` arm
  of `shift` is now `_ => unreachable!()`; it still fails on any `Parameter`.
- New: `line_up_api.rs` pins the public shape (default, setter, `new`, wildcard
  match).

## Loft types marked non-exhaustive

`LoftOptions` and `Loft` are `#[non_exhaustive]`, so the tests, an external
crate, cannot build `LoftOptions` with a struct literal. The option helpers now
use `LoftOptions::default()` with `with_degree` and `with_parameterization`: in
`crates/construct/tests/loft.rs` (`options`), `loft_errors.rs` (`with`),
`loft_boundaries.rs` (`with_degree`, `uniform`) and `loft_properties.rs`
(`scaling_leaves_the_parameters_alone_for_every_parameterization`). They build
the same options as before; no assertion or expected value changed.

`crates/construct/tests/loft_sharp.rs` (`degree1` and three inline options) and
`loft_sharp_boundaries.rs` (`with_degree`, `uniform2`) get the same rewrite.
They build the same options as before; no assertion or expected value changed.

`crates/construct/tests/loft_point.rs` (the parameterization loop in the
point-section test) and `loft_point_boundaries.rs` (`run_degree` and the
uniform degree-2 helper) get the same rewrite. They build the same options as
before; no assertion or expected value changed.

## A loft is one `Loft` made of pieces

`loft_sections` returns one `Loft`, and `Loft::pieces()` gives its `LoftPiece`s.
The four fields that were on `Loft` (`surfaces`, `parameters`, `sections`,
`collapsed`) are now on `LoftPiece`, with the same meaning for each piece. A
loft with no sharp section is one piece. The tests are rewritten to the new
shape; no assertion was weakened and no expected value changed. Every piece's
surfaces, parameters, sections and collapsed sides are still checked exactly as
before.

- `crates/construct/tests/loft.rs`, `loft_boundaries.rs`, `loft_joints.rs`,
  `loft_properties.rs`, `loft_segments.rs`: a result of `loft` is read through
  `pieces()[0]` (`l.surfaces` becomes `l.pieces()[0].surfaces`, and likewise for
  the other three fields). In `loft.rs` (`the_result_has_one_surface_per_segment_and_the_sections_as_given`) and
  `loft_segments.rs` (`a_loft_of_joined_sections_is_unchanged_by_the_snapping`) the piece is bound to a local so
  that clippy's `needless_range_loop` stays quiet; the loops are unchanged.
- `crates/construct/tests/loft_sharp.rs`, `loft_sharp_boundaries.rs`:
  `loft_sections` gives a `Loft` where it gave a `Vec<Loft>`. The helpers
  (`run`, `run_degree`) return `loft.pieces().to_vec()`, and the helpers that
  took `&[Loft]` or `&Loft` take `&[LoftPiece]` or `&LoftPiece`. The tests that
  asserted `got.len() == 1` (`assert_is_the_plain_loft`) now assert
  `got.pieces().len() == 1`. The tests that compare two results piece by piece
  (reversal, translation, scaling) iterate `pieces()`.
- `crates/construct/tests/loft_point.rs`, `loft_point_boundaries.rs`: the same
  rewrite, including `assert_eq!(l.len(), 1)` becoming `l.pieces().len()`, and
  the helpers `assert_cone`, `assert_row_is_point` and `section_distances`
  taking `&LoftPiece`.
- `docs/usage.md`: the `loft` and `loft_sections` doctests read the pieces.

New tests: `crates/construct/tests/loft_pieces.rs`.

## `CollapsedSides` marked non-exhaustive

`CollapsedSides` is `#[non_exhaustive]` (a breaking change; owner decision
2026-12-14), so the tests, an external crate, cannot build it with a struct
literal. The `collapsed` helpers in `crates/construct/tests/loft_point.rs` and
`loft_point_boundaries.rs` now call `CollapsedSides::new(v_start, v_end)`. They
build the same value as before; no assertion or expected value changed. New
tests: `crates/construct/tests/collapsed_sides.rs`.

## B7: the sheet has one side

`square_sheet` is now a one-sided sheet (one face, four free halfedges, kind
`Sheet`). The two-sided body keeps its builder as `two_sided_square`, and its
JSON fixtures are kept under that name, unchanged byte for byte
(`two_sided_square.json`, `two_sided_square_split.json`), so that earlier files are still tested as
loading. `is_sheet` and `can_enclose_alone` are gone: the model follows the
body's kind, and the shell follows the free halfedges. No assertion was
weakened; each change is a body repointed, or an expected value that the
design changes.

- `crates/topology/tests/examples.rs`: `COUNTS` gains the two kept fixtures and
  the sheet's counts become (4, 4, 1) and (4, 5, 2) (the new fixtures). The
  tests that edit or split the old fixture now read `two_sided_square`
  (`sheet_value`); splitting the old fixture is kept as its own test. New:
  `the_sheet_has_one_face_and_four_free_halfedges` and others.
- `crates/topology/tests/body_kind.rs`
  (`every_fixture_loads_with_its_kind_and_is_written_back_byte_for_byte`):
  was "every fixture loads as a solid". The two sheet fixtures now load as
  sheets with a kind key; every other fixture is checked as before. The
  fixture count is 6.
- `crates/topology/tests/entity_tolerance.rs`: the fixture count is 6, and
  `a_fixture_with_values_added_writes_them_last_in_each_object` reads
  `two_sided_square`, whose ids it names.

## B7: the usage guide's square sheet

The first doctest of "Building a body" in `docs/usage.md` now ends with a
one-sided sheet. It still builds the two-sided square and keeps its assertions
on it (4 vertices, 4 edges, 2 faces, valid). Added after them: the back face is
removed, and the sheet has 4 vertices, 4 edges, 1 face, 4 free halfedges, kind
`Sheet`, and is valid. No assertion was removed or changed.

## Loops of arcs and lines are judged (S8a)

In `crates/topology/tests/winding.rs`, `a_loop_of_an_arc_and_a_line_is_not_judged`
and `a_loop_of_half_an_ellipse_and_a_line_is_not_judged` asserted that a half
disc passes `validate()` with every combination of its two faces' senses,
because a loop of an arc and a line was skipped. `validate()` now judges it by
signed area, so they are renamed `..._is_judged` and share
`assert_half_disk_is_judged`. It expects `Ok(())` only where each face's sense
says how its loop winds (the face of the arc's halfedge winds as the arc turns,
the other face the other way), and `WrongLoopWinding` at the first face in the
arena that has the wrong one. The same four sense combinations and both turns
are checked. The assertion is stricter, not weaker: of each four sense
combinations, three used to pass and now fail.

## A spline spur is judged too thin (S8b)

In `crates/topology/tests/nurbs_records.rs`,
`a_body_with_spline_geometry_saves_and_loads` asserted
`body.validate(tolerance()) == Ok(())` before saving and
`loaded.validate(tolerance()) == Ok(())` after loading. Both now expect
`Fault::LoopTooThin` on the face's outer loop. The `validate_structure`
checks and the rest of the test are unchanged.

The body is one spline edge used on both sides, a spur, with weights 5e-324
and `f64::MAX`. It passed only because loops with a spline were skipped. S8b
judges them, and a loop whose area cannot be computed (weights too far apart,
or overflow) counts as too thin. GP approved this on 2026-12-15. A straight
spur in the same place is already refused as `DegenerateLoop`.

## Curved marker paths are judged (S8) — 2026-12-27

Two tests in `crates/topology/tests/collapsed_side_winding.rs` (from P4-19 and
S8b) expected a loop whose marker is not a `Line2` to be skipped. S8 asks for a
marker path of any type, so these loops are judged now. The same shapes are
tested, the right way round as before and reversed, which is now
`Fault::WrongLoopWinding`. Their names stated the old answer, so they are
renamed: `a_loop_is_skipped_if_a_marker_is_not_a_line` is
`a_loop_is_judged_whether_its_marker_is_a_line_or_a_spline`, and
`a_loop_of_one_arc_is_skipped_if_its_marker_is_not_a_line` is
`a_loop_of_one_arc_is_judged_if_its_marker_is_not_a_line`. No other expected
value changed. The owner agreed on 2026-12-27.
`a_loop_of_one_arc_is_skipped_if_its_marker_has_no_record` is new: it keeps the
check that a loop of one arc is skipped, for the only marker that still cannot
be judged.

## Profiles of the sweep ordering tests are scaled down (P4-17 part 2)

In `crates/construct/tests/sweep_boundaries.rs`, the fixtures `not_joined()` (its y coordinates scaled by 1/100 and moved from x = 0, the centre of the unit arc, to x = 0.5) and `offset_profile()` (scaled by 1/100) are changed. The fold check of P4-17 part 2 refuses them on their paths: their swept surfaces were degenerate or folded (`not_joined` reaches the centre of the unit arc, a ratio of exactly 1; on the other paths the ratios are 90, 1.84 and 15). Four tests failed with `SweepFolds`: `the_profile_that_is_not_joined_is_refused_on_a_smooth_path`, `a_loft_error_comes_before_the_frame_error_of_a_sample`, `a_loft_error_comes_before_the_fixed_direction_error_of_a_sample` and `frenet_at_an_inflection_that_only_a_sample_hits_is_refused_at_that_sample`. No assertion, expected parameter or ordering changed, and each test keeps its intent. Other tests using the two fixtures are unaffected.

## A spiral of 16 turns is swept (long spirals in one piece)

In `crates/construct/tests/sweep_between_samples.rs`, only the comment of `a_helix_that_repeats_at_every_sample_is_not_taken_for_a_straight_path` changes. It said that the helix is refused, which followed from the old stall rule; it is swept now, because a sweep no longer stalls while its worst span is too coarse to judge. The test already accepted a built sweep whose side follows the helix, and no assertion or expected value changed.

## A shell or body meets its whole target (M1b)

In `crates/topology/tests/volume.rs`, `assert_whole_best` (used by `a_volume_that_misses_its_target_carries_the_best_of_the_whole_body` and `a_shell_volume_that_misses_its_target_carries_the_best_of_the_whole_shell`) expected `ErrorNotReached` for the tetrahedron at a target of 3e-9 mm³, where two faces miss their share but the errors add up to 2.58e-9. It now expects `Ok` with the same value and error (the sum of the faces' bests) whenever that error is `<=` the target, because the whole target is met (the tetrahedron at 3e-9); otherwise (inverted at 3e-9, whose sum is 5.6e-9, and both at 1e-9) it still expects `ErrorNotReached` with a payload above the target. The inline test `a_missed_share_carries_the_sum_and_otherwise_the_sum_is_returned` in `crates/topology/src/measure.rs` is renamed `a_sum_over_the_target_carries_the_sum_and_otherwise_the_sum_is_returned`: `total` takes the target, and the case with a missed face now uses targets at, over and just under the sum. No assertion was removed.

## Surface mocks and G1, `Surface::moved` — 2026-12-13

`Surface` has a new required method, `moved`. Each of the fifteen test types that implement `Surface`
gains a body of `unimplemented!("not moved in this test")`. No assertion or expected value changed.
The types:

- `Fx` in `crates/geometry/tests/curvature_boundary.rs`, `crates/geometry/tests/tangent_mismatch.rs` and
  `crates/geometry/tests/tangent_mismatch_boundaries.rs`
- `Cone` (a test type, not `geometry::Cone`) in `crates/geometry/tests/shapes/fixtures.rs`
- `Pinch` in `crates/geometry/tests/undefined_normal.rs`
- `Sphere` in `crates/nurbs/tests/curvature_boundary.rs` and `crates/nurbs/tests/tangent_mismatch.rs`
- `Unlisted` in `crates/nurbs/tests/surface/contract.rs`
- `Fold` in `crates/nurbs/tests/surface_creases.rs`
- `UnrecordedSurface` in `crates/records/tests/records.rs`
- `Extrusion`, `WrongSurface` and `Torn` in `crates/shape-checks/tests/splines.rs`
- `Unrecorded` in `crates/topology/tests/records.rs`

Bringing the branch up to date with `gpullela/dev` (2026-12-15) added three more test types that
implement `Surface`, which landed on dev while `moved` was in review. Each gains the same
`unimplemented!("not moved in this test")` body, and no assertion or expected value changed:

- `UnknownSurface` in `crates/geometry/tests/closed_form_pcurve.rs`
- `Sphere` (a test type, not `geometry::Sphere`) in `crates/construct/tests/ends_common/mod.rs`
- `BadZ` in `crates/construct/tests/loft_neighbour_ported.rs`

## The check of the surface at a p-curve allows for rounding (S3 follow-up)

`Body::validate_geometry` now compares the surface at a p-curve with the curve at the edge's tolerance plus `64 * f64::EPSILON` times the curve point's largest coordinate (at least 1), still strictly. Six tests that put a distance exactly at the tolerance, or one ulp past it, at coordinates near 1 move their threshold by that allowance, `2^-46` there. In `crates/topology/tests/geometric_edges_boundaries.rs`: `pcurve_shift_of_the_session_tolerance_fails_just_under_passes_just_over_fails`, `pcurve_shift_below_the_curve_is_measured_the_same`, `pcurve_edge_storing_4s_moves_the_threshold_to_4s`, `along_an_edge_a_sample_just_under_is_skipped_for_a_later_one_at_the_tolerance` and `along_an_edge_the_end_sample_is_checked` now use `S + A` (or `4S + A`) where they used `S` (or `4S`), with the same neighbours one ulp under and over. In `crates/topology/tests/geometric_edges.rs`, `the_first_failing_sample_is_the_one_reported` drifts at `4 (2^-6 + 5 * 2^-48)` instead of `1/16`, so that its third sample still lands exactly on the limit (`2^-6` plus the allowance at a coordinate of 1.25) and is the first fault. Each test keeps its intent: exactly at the limit is a fault, one ulp under passes, one over fails. No case was removed. The vertex checks are unchanged, as the vertex check has no allowance.

## The bodies spoiled for the rounding allowance keep their corners closed (S3 follow-up after S3b)

S3b (#295, merged into `gpullela/dev` after #293 was written) checks that the p-curves of a loop meet at each corner, at the bare tolerance. The bodies that test the allowance moved one p-curve off its curve, which opened a gap of the same size at both of its corners, so nine tests that expect `Ok(())` got `PcurvesApart`. Their helpers now move the matching ends of the neighbouring p-curves in the same loop by the same amount, but by no more than half the tolerance: the neighbours stay inside the tolerance, and each corner's gap stays inside the larger of the tolerances there. The p-curve under test is unchanged, and no assertion, expected value or case changed.
- `crates/topology/tests/geometric_rounding.rs`, helper `square` (sides 1 and 3 meet side 0): `at_the_kernel_tolerance_the_bound_is_the_tolerance_plus_the_allowance`, `a_distance_over_the_tolerance_by_less_than_the_allowance_passes`, `the_allowance_scales_with_the_largest_coordinate`, `near_the_origin_the_allowance_is_that_of_a_coordinate_of_one` and `a_stored_value_moves_the_bound_by_the_allowance_too`. Helper `turned`: the ends of the two lines that meet the moved arc are moved round the axis by an arc of at most `K / 2`, for `an_edge_storing_its_move_round_a_cylinder_passes`.
- `crates/topology/tests/geometric_edges_boundaries.rs`, helper `shifted` (edge 1's along and edge 3's against p-curves meet edge 2's), through the new `end_moved`: `pcurve_shift_of_the_session_tolerance_fails_just_under_passes_just_over_fails`, `pcurve_shift_below_the_curve_is_measured_the_same` and `pcurve_edge_storing_4s_moves_the_threshold_to_4s`.

The other tests that use these helpers (`a_real_gap_over_the_stored_value_still_fails`, `a_vertex_off_its_curve_gets_no_allowance`, `an_honest_square_passes_at_every_height`, `pcurve_vertex_storing_4s_does_not_widen_the_check` and the rest of the `shifted` cases) get the same bodies, and their results are unchanged. With the allowance set to 0 in `check_surface_at_pcurve`, all nine fail with `PcurveOffCurve`, none with `PcurvesApart`, so they still test the allowance.

## A solid must be the right way out (S9) — 2026-12-24

`Body::validate_geometry` now also refuses a solid with a shell that is inside out (`GeometricError::ShellInsideOut`), or whose way out cannot be told because its volume is no larger than its error (`ShellUndecided`). It accepted both before. A sheet is not judged.

These tests expected `validate_geometry` to accept such a solid, and now expect the new faults. The solids are the same:

| Test | It was | It is |
|---|---|---|
| `an_inside_out_solid_passes_the_checks_with_a_negative_volume` in `crates/kernel/tests/layered.rs` | `Ok` | `ShellInsideOut`. `validate` is still `Ok`, and the volume is the same |
| `a_stack_downwards_is_inside_out` in `layered_stack.rs` and `a_round_stack_downwards_is_inside_out` in `layered_small.rs` there, through the shared `check` | `Ok` | `ShellInsideOut`, wherever the volume that the test worked out by hand is negative. `Ok` as before where it is positive |
| `every_json_fixture_passes` in `crates/topology/tests/geometric_edges.rs`, for `two_sided_square.json` and `two_sided_square_split.json` | `Ok` | `ShellUndecided` as saved, which is as a solid, since the two faces of that square are in one place. `Ok` once the test makes it a sheet |

The other tests keep their expected values, and their bodies become sheets, since the checks they are about are the same for a solid and a sheet:

- **Two faces back to back.** Many tests of the geometric checks use a body whose two faces lie on one surface with the same edges. It encloses nothing, and was a solid because `Body::new` makes one. The builders of these bodies now call `set_kind(BodyKind::Sheet)`: in `geometric_edges.rs`, `geometric_edges_boundaries.rs`, `geometric_loops.rs`, `geometric_loops_boundaries.rs`, `geometric_rounding.rs`, `geometric_samples.rs` and `fitted_pcurve_on_the_edge.rs` in `crates/topology/tests`, and in `crates/kernel/tests/locate_corners.rs`.
- **Bodies turned inside out on purpose.** `a_loop_that_follows_its_markers_passes` and `a_path_that_ends_one_step_from_its_neighbour_passes` in `collapsed_side_ends.rs`, and `a_marked_body_survives_saving_and_loading` and `a_marked_body_survives_json` in `collapsed_side_records.rs`, make the body a sheet when they invert it.

Some helpers in `extrude.rs`, `revolve.rs` and `revolve_on_axis.rs` in `crates/kernel/tests` are now `pub`, for the new `right_way_out.rs` there.

## The P5-1 trial sews with `Body::sew_edges` (P5-7, part 3) — 2026-12-16

The trial `sew` in `crates/topology/src/sew_or_count/mod.rs`, which joined two free cycles by rewriting private fields, now calls `Body::sew_edges` for each pair of halfedges, with the two vertices of the halfedge on the first cycle as survivors. Its cycle walk, its check that the cycles are of equal length and its check that each merged pair of vertices is at one position stay. The eight tests in `sew_or_count/cases.rs` and `sew_or_count/hole.rs` are unchanged: the same counts, volumes, `validate()` and kept IDs, and all pass. The bodies may differ in which halfedge is an edge's own and which halfedge a vertex names as outgoing; `realize` builds the geometry from whichever halfedge is the edge's own, so no check reads the difference. The trial `split_edge` is unchanged. No assertion was weakened or removed.

## Curve and p-curve test types gain `restricted` (P5-3) — 2026-12-16

`Curve::restricted` and `Curve2::restricted` are required methods, as `Curve::moved` is, so every test type that implements either trait gains a body, `unimplemented!("not restricted in this test")`. None of these tests restricts a curve. Additions only: no assertion, expected value or case changed. `crates/shape-checks` gains `numeric` as a dev-dependency (a crate of this workspace), since the `Curve` method names `numeric::Tolerance`.

- `Curve`, 25 types: `Helix` in `crates/construct/tests/frames_pointwise.rs`, `path_frames.rs`, `sweep.rs` and `path_frames_boundaries.rs`; `Cusp` and `Parabola` in `frames_pointwise_boundaries.rs`; `Fake` in `frames_pointwise_thresholds.rs`; `Cracked`, `Cut` and `Fragile` in `path_frames_boundaries.rs`; `Kinked` in `crates/geometry/tests/breaks.rs`; `Unknown` in `closed_form_pcurve.rs`; `Flat` in `shapes/curve2.rs`; `Helix` in `shapes/fixtures.rs`; `Corner` and `Poly` in `tangent.rs`; `Flat` and `Unbroken` in `crates/nurbs/tests/contract.rs`; `Stall` in `creases.rs`; `Unrecorded` in `crates/records/tests/records.rs`; `Spline` and `Wrong` in `crates/shape-checks/tests/splines.rs`; `Spy3` in `crates/topology/tests/geometric_samples.rs`; `StuckLine` in `transform.rs`.
- `Curve2`, 13 types: `AnglePath` in `crates/construct/tests/ends_common/mod.rs`; `Path` in `crates/geometry/tests/curvature_boundary.rs` and `tangent_mismatch.rs`; `Poly2` in `tangent.rs`; `Angle` in `crates/nurbs/tests/curvature_boundary.rs` and `tangent_mismatch.rs`; `UnrecordedCurve2` in `crates/records/tests/records.rs`; `Bumped` in `crates/topology/tests/geometric_edges_boundaries.rs` and `geometric_loops_boundaries.rs`; `Spy2` in `geometric_samples.rs`; `UnrecordedPCurve` in `records.rs`; `Segment2` in `winding.rs`; `Unrecorded` in `winding_splines.rs`.

Two tests restored from b32f1bc (the earlier start of this task, never on `gpullela/dev`) changed before landing: the just-under case for an ellipse with equal radii in `crates/geometry/tests/curve_part.rs` compares with what `Ellipse::new` reports, since its inscribed polygon is a few ulps under the parameter length; and the straight spline in `crates/nurbs/tests/curve_part.rs` runs from 0 to 1 over [0, 1] instead of 0 to 10 over [0, 10], so its inserted control point is exactly the parameter. The accepted and refused cases are unchanged.

Edit (2026-12-16): the implementation commit (662b80c) also changed `an_arc_length_scales_with_the_radius` in `crates/geometry/tests/curve_part.rs`, written in 12531a1, not b32f1bc: its ellipse case expected `ExtentBelowTolerance { extent: 2.0 * under }` and was changed to compare with `Ellipse::new`'s error. Comparing with the constructor was near-circular, since `restricted` and `Ellipse::new` call the same `check_arc_length`. Both ellipse just-under cases now check the reported extent independently: at most the radius times the parameter length, and within a relative 1e-14 of it. `a_length_of_exactly_the_tolerance_in_the_middle_of_the_domain` gained `Circle` and the one-ulp-over case. Additions and a tighter check only; no accepted or refused case changed.

## The progress map test checks pictures instead of a text map — 2026-12-16

The README's text map from #319 is replaced by SVG pictures, so two tests in `crates/topology/tests/progress_map.rs` change what they check. `readme_map_matches_the_progress_table` compared the README's text map with one worked out from docs/PROGRESS.md; it now checks that the README shows the score badge and both treemaps, and three new tests (`dark_treemap_matches_the_progress_table`, `light_treemap_matches_the_progress_table`, `badge_matches_the_progress_table`) compare the pictures with ones worked out from the table, byte for byte. `map_groups_features_by_area_in_table_order` compared a two-area text map; it now compares the grouping itself (same rows, same areas, same order). The score, area-word and parser tests are unchanged. No state in PROGRESS.md changed.

## `BodyRecord` literals gain `parents` (P5-6a) — 2026-12-17

`BodyRecord` has a new field, `parents`, so every test that builds one with a struct literal gains `parents: Vec::new()`. Additions only: no assertion, expected value or case changed. The literals are in `crates/topology/tests/body_kind.rs` (two), `body_kind_boundaries.rs`, `free_halfedges.rs`, `invert_free.rs` and `two_bodies.rs`.

## The `step` crate's tests are removed with the crate (#328) — 2026-12-19

Every test and golden file of the `step` crate was removed together with the crate. No test of another crate changed; `crates/topology/tests/progress_map.rs` is unchanged, and the pictures and README table it checks were regenerated because `docs/PROGRESS.md` lost its STEP rows. GP approved the removal of the tests for this PR only (2026-12-19).

## The vertex-only face asks about a spline surface (P5-18, cone, sphere and torus) — 2026-12-19

In `crates/kernel/tests/locate.rs`, `a_face_whose_only_boundary_is_a_vertex_has_that_vertex_and_nothing_inside` ended by asking about a face on a `Sphere` and expecting `UnsupportedSurface`. A sphere is now supported, so the same check asks about a face on a `NurbsSurface` (a flat bilinear patch), which is still unsupported, with the same expected error. The sphere's own vertex-only case is in `a_cone_sphere_or_torus_face_with_only_a_vertex_has_that_vertex_and_nothing_inside` in `locate_curved.rs`. The `FRAC_PI_2` import, now unused there, is dropped. Nothing else in the file changed.

## The vertex-only face asks about a foreign surface (P5-18, spline surfaces) — 2026-12-19

In `crates/kernel/tests/locate.rs`, `a_face_whose_only_boundary_is_a_vertex_has_that_vertex_and_nothing_inside` ended by asking about a face on a `NurbsSurface` (a flat bilinear patch) and expecting `UnsupportedSurface`. A spline surface is now supported, and no surface in the workspace is left unsupported, so the same check asks about a face on a surface of a kind that `locate_in_face` does not know: a test-local type that wraps a `Plane` and is not itself one. The expected value, `Err(LocateError::UnsupportedSurface)`, and the point asked about are unchanged. Faces on spline surfaces are tested in `locate_spline.rs`. Nothing else in the file changed.

## A circle with a cylinder is solved, so its "not solved yet" test goes (P5-16, part 2) — 2026-12-17

`a_circle_with_a_cylinder_is_not_solved_yet` in `crates/intersect/tests/curve_surface_types.rs` (from #322) asserted `UnsupportedCurve` for a pair this PR now solves, so it is removed, with the `Circle` and `Cylinder` imports only it used. It was a placeholder for the missing case, not a check of behaviour that stays. `a_curve_that_is_not_a_line_circle_or_ellipse_is_unsupported` still covers `UnsupportedCurve`, and the new `crates/intersect/tests/curve_conic_cylinder.rs` covers the solved pair. No other test changed.

## A leaning plane with a cylinder is solved (P5-13, part 2) — 2026-12-25

Part 1 of P5-13 refused a plane that leans to a cylinder's axis, and two of its tests expected `UnsupportedSurface` there. Part 2 cuts the circle or the ellipse, so those expectations change. The planes, the cylinders and the names of the tests are the same.

In `a_tilt_is_judged_over_the_height_of_the_cylinder` (`crates/intersect/tests/surface_plane_cylinder_lines.rs`), for a height just over the one at which the tilt reaches the tolerance, each of the angles expected `UnsupportedSurface`. They now expect two arcs of an ellipse, except 1e-10 rad over 1e5 mm, which expects `ToleranceNotMet`: that ellipse is 4e10 mm long, and its points round by more than the tolerance. The case below the threshold still expects two curves, and now also says that they are lines.

In `a_cylinder_shorter_than_the_tolerance_is_an_error` (`crates/intersect/tests/surface_moved_patches.rs`):

- at 0, 1e-9 and 0.3 rad from square, a ring shorter than the tolerance expected `UnsupportedSurface`, and now expects a result that is not empty;
- at 50 degrees from the axis and a height of 1.1 times the tolerance it expected `UnsupportedSurface`, and now expects arcs of an ellipse.

The plane along the axis still expects the error for those rings, so the name still says what the test is for, though no longer of every plane in it.

## Two cylinders with a closed form are solved (P5-14) — 2026-12-25

`a_surface_that_is_not_covered_yet_is_an_error` in `crates/intersect/tests/surface_planes.rs` expected `UnsupportedSurface` for a cylinder with itself, as a pair that no task had solved yet. It is one surface, and P5-14 returns `Coincident` for it, so the pair is replaced by two cylinders whose axes cross and whose radii differ, which P5-15 takes. The other two pairs and the expected error are the same.

## Two cylinders where one passes right through the other are solved (P5-15, part 1) — 2026-12-26

P5-14 refused every pair of cylinders with no closed form. Part 1 of P5-15 solves those that are apart and those where every ruling of the thinner reaches the tolerance or more into the wider, so three tests change. The names of the tests are the same.

- `a_pair_without_a_closed_form_is_an_error` (`crates/intersect/tests/surface_cylinders.rs`): two of its three skew or unequal pairs are now solved, one as `Empty` and one as two curves. They are replaced by two pairs where the thinner only dips into the wider, which are still `UnsupportedSurface`. The third pair and the thin pair are the same.
- `radii_that_differ_by_the_tolerance_are_not_equal` (same file): where the radii differ by the tolerance or more, it expected `UnsupportedSurface`, and now expects two closed curves and no crossing points. The expectations below the tolerance are the same.
- `a_surface_that_is_not_covered_yet_is_an_error` (`crates/intersect/tests/surface_planes.rs`): the crossing cylinder of radius 1 is moved 2 along y, so that it only dips into the other, which is still `UnsupportedSurface`.

## Two cylinders where only some rulings meet the other are solved (P5-15, part 2) — 2026-12-26

Part 1 of P5-15 left `UnsupportedSurface` for two cylinders where only some rulings of the thinner meet the wider, and for those that touch. Part 2 gives one curve for the first and the new `SingularIntersection` for the second, so seven tests change what they expect. Their names are the same, and so are their shapes unless it says otherwise.

- `cylinders_the_tolerance_or_more_apart_do_not_meet` (`crates/intersect/tests/surface_cylinder_branches.rs`): just under the tolerance apart, it expected `UnsupportedSurface`, and now expects `SingularIntersection`.
- `a_tilt_is_judged_over_the_height_of_the_patches` (`crates/intersect/tests/surface_cylinders.rs`): where the tilt is over the limit and the axes pass 2 mm apart, it expected `UnsupportedSurface`, and now expects two curves that are not lines, as where the axes meet.
- `axes_that_miss_by_the_tolerance_do_not_meet` (same file): with one radius and axes that miss by the tolerance or more, it expected `UnsupportedSurface`, and now expects one closed curve and no crossings.
- `a_pair_without_a_closed_form_is_an_error` (same file): its three pairs with radii over the tolerance expected `UnsupportedSurface`, and now expect one curve. Two pairs that touch are added, which expect `SingularIntersection` and where it is. The pair thinner than the tolerance still expects `UnsupportedSurface`. So the name now holds only for the pairs that touch or are thin.
- `the_axes_are_parallel_under_the_tolerance_and_not_at_it` (`crates/intersect/tests/surface_cylinder_limits.rs`): at the limit it expected `UnsupportedSurface`, and now expects two arcs that are not lines.
- `a_lean_that_flattens_a_wide_cross_section_is_not_parallel` (same file): it expected `UnsupportedSurface`, and now expects `Empty`. The lean moves the two patches, 0.1 mm high, past each other where the circles cross, 4 m from the plane of the axes. Taken as parallel they would give two lines.
- `a_surface_that_is_not_covered_yet_is_an_error` (`crates/intersect/tests/surface_planes.rs`): its pair of cylinders is solved, and is replaced by the cylinder with the sphere, which is still `UnsupportedSurface`. The new `crates/intersect/tests/surface_cylinder_loops.rs` has pairs of that kind.

`parallel_axes_of_radii_too_large_to_square_are_a_typed_error` (`crates/intersect/tests/surface_cylinders.rs`) gains one pair, of very different radii. No expectation in it changed. Five helpers of `surface_cylinder_branches.rs` are now `pub`.

## The layered builder's test helpers describe several layers (P4-21, part 2) — 2026-12-22

The helpers in `crates/kernel/tests/layered.rs` (`Prism`, `Parts`, `check`, `check_report`) described one layer. They now describe a stack of rings, each the outline scaled and moved, and are shared with the new `crates/kernel/tests/layered_stack.rs`. `check` compares counts with the formulas for `n` segments and `m` layers, which for one layer are the ones it had, and takes the volume's error against the size of the expected volume, so that a negative one can be checked. No `#[test]` function in the file changed, and no expected value.

## The layered builder's test helpers build sheets too (P4-21, part 3) — 2026-12-22

In `crates/kernel/tests/layered.rs`, `Parts` gains `build_sheet`, which leaves out the caps. `check_report` passes over free halfedges when it looks for the vertices round a face, and looks for the caps on a solid only. It and some helpers there and in `crates/kernel/tests/layered_stack.rs` become `pub` for the new `crates/kernel/tests/layered_sheet.rs`. `check` still asserts that the solids it is given are solids, so nothing is checked less. No `#[test]` function changed, and no expected value.

## A marked body is saved with its marker (P4-19) — 2026-12-22

`a_marked_body_is_not_saved_without_its_marker` in `crates/topology/tests/collapsed_side.rs` expected `record()` to refuse a body with a collapsed-side marker, with `NoGeometryRecord`, because the record had no place for one (P4-18, PR #351). P4-19 adds the place, so the expectation is reversed and the test is now `a_marked_body_is_saved_with_its_marker`: the record is the unmarked body's with the marker on that halfedge and nothing else changed. The check that taking the marker off gives the unmarked record back stays. That a marker is never dropped silently is still tested: a marker whose p-curve has no record is `NoGeometryRecord` in `a_path_without_a_record_cannot_be_saved` in `collapsed_side_records.rs`.

`HalfEdgeRecord` has a new field, `collapsed_side`, so every test that builds one with a struct literal gains `collapsed_side: None`: three literals in `crates/topology/tests/body_kind.rs`, and one each in `body_kind_boundaries.rs`, `free_halfedges.rs` and `invert_free.rs`. Additions only. The comment of `links` in `collapsed_side_invert.rs` said that a cone has no record; it now says so of a sphere only.

## The layered builder takes rings of one and two edges (P4-21, part 4) — 2026-12-22

`fewer_than_three_segments_are_refused`, in `crates/kernel/tests/layered.rs` and in `crates/kernel/tests/layered_sheet.rs`, asserted that rings of 0, 1 and 2 segments are refused, with the message "ring has N segments, expected at least 3". It held the place of rings of one and two edges until they were built, as the decisions of #350 say, and they are built now. Each is renamed `a_ring_without_points_is_refused` and keeps the case of 0 segments, whose message now ends "at least 1". The new `crates/kernel/tests/layered_small.rs` builds the other two, as solids and sheets.

The helpers in `layered.rs` check more. `check` and `check_report` take the new trait `Stack`, which `Prism` implements, so that they serve the circles of `layered_small.rs`. `Parts::build` and `build_sheet` run the report's checker on every body they build, so the checks no longer repeat it. `check_report` also compares the faces on the two sides of every edge, since with one or two segments the vertices round a side do not tell it from the others. No other `#[test]` function changed, and no other expected value.

## The volume flip tests find the flip from the failing call's own sum (freeze fix) — 2026-12-23

In `crates/topology/tests/volume.rs`, `a_volume_target_flips_from_failing_to_met_where_the_sum_meets_it` and `an_inverted_volume_target_flips_from_failing_to_met_where_the_sum_meets_it` found the flip by bisecting down to neighbouring floats, about 50 volume computations a flip. At opt-level 0 they took 621 s and 392 s on the development box. In the unmutated baseline of nightly run 51035001796 the first went over nextest's 600 s limit, and the second took 529 s. The helper `flip` now tries the summed error that the failing call carries as the target, then the floats beside it, and bisects only if the flip is at none of them: 4 computations a flip, 42 s and 25 s. It also returns what the call gave at both targets, so `assert_flip_between` does not compute them again.

Nothing asserted changed: the same brackets fail and meet, the two targets are neighbouring floats, the upper one is met with a value that brackets the exact volume, and the lower one fails with a payload error above it. No number is hardcoded. With `missed && total.error >= target` in `total()`, and with a sum that fails whenever a face missed its share, the old and new tests both fail. With the summed error replaced by the worst face's, both old and new flip tests pass; three other tests in the file fail.

## The two quadratic-time tests compare times taken over the same stretch — 2026-12-23

`a_cluster_of_distinct_vertices_validates_in_quadratic_time` in `crates/topology/tests/coincidence.rs` and `speed_a_mutually_coincident_cluster_is_not_worse_than_quadratic_by_much` in `mixed_coincidence_boundaries.rs` failed now and then on a busy machine. Each took the fastest of four runs at 500 and at 2000 vertices and asked for a ratio under 32. A short run can fit in a quiet moment that is too short for any long one, so the ratio rose with the load: up to 33 in a trial where another process came and went on the same CPU.

Both now call `assert_quadratic` in the new `crates/topology/tests/growth.rs`. A round times one large body between two halves of 16 small ones, so that both sides last about as long and are slowed alike. The sizes are 250 and 1000, still four times apart, to keep the tests short. The limit is 23, lower than before. That the bodies validate is still asserted in every run.

The ratios here are what trials gave, not bounds. In these trials single rounds had a ratio of about 13, and 21 at most under load. With a cubic check (`covered[b] = None` in `check_coincidence`) every round in these trials was 62 or more and both tests failed, in a debug and in an optimised build. Under heavier load a single round can pass 23: the highest seen were 22.3 at opt-level 0, 22.6 at opt-level 1 and 34.9 in a release build, and the lowest cubic round seen was 49.0, at opt-level 1. That is why no single round decides: the test passes or fails when 5 rounds agree (25 without debug assertions, where a round is shorter).

CI's main test jobs build at opt-level 1 with debug assertions. With those settings 0 of 70 runs failed, and with the cubic check 5 of 5 failed.

## Tests that hung on the last bits of the maths library — 2026-12-25

Another maths library may give a sine, an `atan2` or a `hypot` one float away from this box's. These tests could turn red on such a library. Each still shows what it showed.

| Test | It was | It is | Why it is stable |
|---|---|---|---|
| `corner_angles_match_the_worked_values` (nurbs) | The worked angles within `4e-16` | Within `4 EPSILON`, two ulps of a number in [2, 4) | In [2, 4) one ulp is 4.4e-16, so `4e-16` asked for the exact value there. The angles checked to the bit did not change |
| `the_angle_is_accurate_near_zero_and_near_pi` (geometry) | Near pi, within `4e-16` | Within `4 EPSILON` | As above. Near 0 the bound did not change |
| `circle_both_sides_of_the_seam` (geometry) | On the seam, exactly 1 or within `EPS` of `1 + TAU` | Within `EPS` (1e-9) of either | One float inside either end is as right |
| `every_interval_is_cut_after_a_fit_that_stalls` (fit) | The case of degree 4, 30 degrees, 1e-3 | Degree 4, 55 degrees, 3e-4 | The first stalled or not by the last bits. The new one stalled for every one of many ways of moving them |
| `a_row_that_is_missed_is_an_error` (fit) | The fit that succeeds has `g` = 1e-4 | `g` = 1e-3 | At 1e-4 the residual was close to the limit of 1e-12. The two refused fits did not change |
| `a_spline_lens_thinner_than_its_bound_is_refused_not_misjudged` (topology) | Two circular arcs made into splines, radius 1e3 to 1e12 | Two rational quadratics from points worked out with no sines, radius 1e3 to 1e20 | From radius 1e8 on the circle's spline was rounded by more than the lens is thick, so which way it turned hung on its sines. The new loop is the same everywhere. It is judged up to 1e16 and refused from 1e17 |

The lens test no longer turns a circle into a spline. `a_spline_lens_that_lies_on_its_chord_is_too_thin` still does, at 1e12.

## A turn inside a step when p-curves are split at surface breaks — 2026-12-23

The new `crates/topology/tests/area_break_turns.rs` and `area_break_turns_exact.rs` use helpers of `area_u_breaks.rs` and `area_u_breaks_exact.rs`, so those are now `pub`. The test surface `Probe` in `area_u_breaks.rs`, when told to hide its breaks, hides the `v` breaks as well as the `u` breaks, since the new tests measure with the break in either. The surfaces on which the older tests hide breaks have no `v` break, so those tests measure what they did before. `Fraction` in `area_u_breaks_exact.rs` now adds over a common denominator, so that the new exact areas do not overflow; its values are the same. No `#[test]` function changed, and no assertion or expected value.

## Placeholder tests for splines with a plane now expect the answers (P5-17, part 2) — 2026-12-23

Part 1 of P5-17 solved only the crossings of a spline with a plane. Its tests of the other cases, in `crates/intersect/tests/curve_spline_plane.rs`, held their place by expecting `UnsupportedCurve`. Part 2 solves these cases, so seven of the tests now expect the answer. The curves and the names of the tests are the same.

| Test | Expected now | Why |
|---|---|---|
| `a_rational_dip_with_its_lowest_point_inside_the_band` | One `Tangent` point at the lowest point | The curve comes within the tolerance and goes back to the side it came from |
| `a_dip_to_just_inside_the_near_side_of_the_band` | One `Tangent` point at 0.5 | The same, with the lowest point just under the tolerance before the plane |
| `a_dip_to_exactly_the_plane` | One `Tangent` point at 0.5 | The same, with the lowest point on the plane |
| `a_dip_to_just_inside_the_far_side_of_the_band` | One `Tangent` point at 0.5 | The same, with the lowest point just under the tolerance past the plane |
| `a_spline_that_starts_just_inside_the_band` | One `Tangent` point at 0, the start | The start is less than the tolerance from the plane, but the curve moves away without reaching it |
| `a_spline_that_ends_exactly_on_the_plane` | One `Transversal` point at 1, the end | The end is on the plane, and the curve is still heading through it there |
| `a_spline_that_stays_just_inside_the_band` | `LiesIn`, with a deviation of the height itself | Every point is less than the tolerance from the plane |

`a_spline_through_the_side_of_a_cylinder` still expects `UnsupportedCurve`, until part 3. No other expected value changed.

## The placeholder test for a spline with a cylinder now expects the crossing (P5-17, part 3) — 2026-12-23

`a_spline_through_the_side_of_a_cylinder` in `crates/intersect/tests/curve_spline_plane.rs` held the place of splines with a cylinder by expecting `UnsupportedCurve`. Part 3 solves them, so it now expects one `Transversal` point at 0.5, where the curve goes through the wall. The curve, the cylinder and the name of the test are the same.

`judged` and `samples` in `curve_spline_oracle.rs` are now shared with the tests for cylinders. `samples` takes the function that measures a height, and `judged` the rounding of the heights, which is larger for a distance from an axis. For a plane both are what they were. Some helpers in `curve_conic_cylinder.rs` and `curve_conic_cylinder_flat.rs` become `pub` for the same reason. No other integration test changed, and no other expected value there.

## The placeholder test for a spline with a line now expects the crossing (P5-36, splines) — 2026-12-29

`a_spline_is_not_solved_yet` in `crates/intersect/tests/curve_curve_types.rs` (from #426) held the place of curve with curve for splines, by expecting `UnsupportedCurve` for a spline that crosses a line, in both orders. The pair is solved now, so the test is replaced, in the same place, by `a_spline_crosses_a_line_and_a_curve_of_another_kind_is_refused`:

- The same two curves give one `Transversal` point at (5, 0, 0), at parameter 5 on both, and no stretch, in both orders. A second line that starts elsewhere tells the two parameters apart.
- `UnsupportedCurve` is still expected, in both orders, for a kind of curve that is not solved, with the spline and with the line.

Some helpers in `crates/intersect/tests/curve_curve_random.rs` become `pub`, for the tests of splines. No other test changed.

## Pairs with a spline that meet at an end are answered (P5-36, splines, part 2) — 2026-12-29

`pairs_that_meet_at_an_end_or_run_together_are_answered_or_refused` in `crates/intersect/tests/curve_curve_splines.rs` lists pairs with the number of points and stretches that each has, or `None` if it is refused with `UnsupportedCurve`. Part 1 refused all that meet at an end or run together. These are solved now, so their `None` is a count:

- One point: an end on a line, one just under the tolerance from it, a line that ends on a spline, two curves end to end, and a line or a spline through the seam of a closed curve.
- One stretch: a copy, a closed copy, and a spline along a line between ends.

The pairs that run together up to a corner, a knot or a place where a spline turns back are still refused, as are curves of another kind that end on the spline or lie along it. No pair was taken out.

## Pairs with a spline that run together up to a knot are answered (P5-36, splines, part 3) — 2026-12-29

`pairs_that_meet_at_an_end_or_run_together_are_answered_or_refused` in `crates/intersect/tests/curve_curve_splines.rs` still had `None`, for a refusal, for the pairs that run together up to a corner or a knot. They are solved now, so their `None` is a count:

- One stretch: a line with a spline's straight part up to a corner, between two corners (the line written as a spline too), over two sides that are the tolerance long together, and between two places where the spline turns back; two polylines from their common end to a corner just over the tolerance away, in either direction of each; and two splines along one bend between two knots, also with a third knot close by.
- Two stretches: a line with a spline that goes along it and straight back.
- One point: a shallow crossing over two knots.

What is still refused stays in the list: curves of another kind that end on the spline or lie along it. No pair was taken out.

`large_splines_side_by_side_share_a_stretch_or_are_refused` in `crates/intersect/tests/curve_curve_steps.rs` expected `BudgetExceeded` for a 10 m circle written as a spline beside one that is wider by 0.9 of the tolerance. Their control points settle them now, so they have one stretch, and so has a part of the wider one. One that is wider by 1.1 of the tolerance is still refused, and that is checked too.

## How far a piece has to move to say where a spline heads at its end (P5-17, part 3) — 2026-12-24

Three unit tests in `crates/intersect/src/curve_surface/spline.rs`, from part 2, check the rounding at which a Bezier piece no longer says on which side the curve leaves its end. Part 2 asked for a largest move of `2^degree` times the rounding. That gave a straight line written at a high degree a `Tangent` where it goes through the surface, so now a first control point that moves by more than the rounding is enough. The pieces, the answers on either side and the names of the tests are the same. The rounding at which the answer changes is not:

| Test | It was | It is | Why |
|---|---|---|---|
| `a_piece_flat_to_rounding_does_not_say_where_it_heads` | 0.125 | 0.25 | The first control point moves by 0.25 |
| `extending_a_piece_magnifies_its_rounding` | 0.75 / 16 | 0.375 / 4 | It moves by 0.375, and extending the piece makes the rounding 4 times as large |
| `a_piece_of_few_parameters_moves_by_less_than_it_seems_to` | 0.09375 | 0.1875 | It moves by 0.25, less an eighth of the second move, 0.5 |

## A sharp section and a point at the end are built now (P4-29, part 1) — 2026-12-25

`loft_solid` and `loft_sheet` refused every sharp section and every point by name until P4-29, as the decisions file of PR 402 says. Part 1 builds a sharp section between the ends and a point at the last section, so one test in `crates/kernel/tests/loft_boundaries.rs` loses cases. Its name, its sections and the other cases are the same.

- `sharp_sections_and_points_are_refused`: the sharp section in the middle (`at = 1`) and the point at the last place (`at = 2`) are not asked to be refused any more. What is left is a sharp first or last section, a point first or in the middle, and the first of them named when more than one is wrong. The cases that left are built by `crates/kernel/tests/loft_sharp.rs` and `crates/kernel/tests/loft_point.rs`. The test of the messages in that file, `errors_say_what_is_wrong`, is unchanged: its two cases are still refused, and the text of `SharpSection` and `PointSection` still has the words it looks for.

`check_saved` in `crates/kernel/tests/loft.rs` is `pub`, for `loft_point.rs`. Nothing else in that file changed.

## A point at the first section is built now (P4-29, part 2) — 2026-12-25

Part 1 built a point at the last section only, and `loft_solid` and `loft_sheet` still refused a point at the first one. Part 2 builds it, with a point at each end, so three tests that had cases for a point first change. A point between the ends is refused as before. `SharpSection` keeps its message, and `PointSection` has a new one, "section {n} is a point but is not at an end of the loft", where it was "section {n} is a point which is not supported there", since a point is supported at each end now; `errors_say_what_is_wrong`, below, looks for the words `is a point`, which it still has.

- `sharp_sections_and_points_are_refused` (`crates/kernel/tests/loft_boundaries.rs`): the point at the first place (`at = 0`) is not asked to be refused any more: it is built, or, with these sections, which have different numbers of segments, refused by `SegmentCount`, which is not what the test is about. What is left is a sharp first or last section, a point in the middle (`at = 1`), and the first of them named when more than one is wrong. The comment above it says so now. The first-point cases are built by `crates/kernel/tests/loft_point_start.rs`, and the segment count after a first point is in `errors_from_lining_up_count_the_curve_sections_after_a_first_point` there.
- `errors_say_what_is_wrong` (`crates/kernel/tests/loft_boundaries.rs`): its case for `PointSection` was a point first, `"section 0 is a point"`. A point first is built, so the case is a point between two sections, `"section 1 is a point"`. Its case for `SharpSection` is the same. The text of the messages that it looks for is the same words, `is a point`.
- `only_the_last_section_may_be_a_point` (`crates/kernel/tests/loft_point.rs`, new in part 1): its two cases for a point first (`at = 0`) are not asked to be refused any more. They are built by `loft_point_start.rs`. It keeps the case of a point between two sections, and adds one for a point in the third place of four. Its name is kept, so that no test is lost, and its meaning stays true of the sections after the first. The cases of a point that is sharp and a point alone are the same.

The helpers of `loft_point.rs` are `pub` now, for `loft_point_start.rs`: `apex`, `ending_at`, `built`, `markers`, `area`, `assert_area` and `free_edges`. `check_point` and `check_uprights` are the same checks, in terms of `check_valid`, `check_apex`, `check_runs_to` and `check_no_cap`, which the new file calls with the start. Nothing else in that file changed.

## The note on the loft that dips below its first cap is corrected — 2026-12-26

`loft_solid` refuses a side that passes through a cap now. The comment on `nearly_coincident_sections_fold_the_loft_through_its_cap` in `crates/kernel/tests/corpus_hard_inputs.rs` said that its side passes through the flat cap, and that building it is wrong. It does not: the radius is over 1 wherever `z` is under 0, so the side passes through the plane of the cap outside the cap. Only the comment changed. The name, the sections, every assertion and every expected value are the same, the solid is still built, and the name says more than is true. `crates/kernel/tests/loft_cap.rs` has the case with the middle circle narrower, which is refused.

## The unit test of a wall along the outline of a cap has a new budget — 2026-12-26

`a_crossing_along_the_outline_runs_out_of_work` in `crates/kernel/src/cap_crossing.rs` is added by the same pull request, and is not on `gpullela/dev`. It gave a wall on the outline 1000 patches of work and expected `Undecided`. Such a wall is within the tolerance of the outline and is decided now, which is what the documentation promises. With the same wall it is `Undecided` with 10 patches and `None` with 1000.

## The boolean is public — 2026-12-27

Two changes of syntax in existing tests, with the same checks and expected values. `BooleanRole::IntersectionEdge` and `IntersectionVertex` are now written `{}`, so that a field can be added, in `crates/kernel/src/assemble/tests/history.rs`. `BooleanOptions` is no longer `Copy`, so the loop in `crates/kernel/src/assemble/tests/box_drum.rs` that passes one set of options to `run` again and again clones it.

## A boolean's result is made with its report (P5-29, part 2) — 2026-12-27

`BooleanResult::new` takes the change report too, so `the_result_hands_back_its_body` in `crates/kernel/src/boolean/tests.rs` passes an empty one. Its assertions are the same.

In `crates/kernel/src/assemble/tests.rs`, `assert_sound` also checks the history of each result, with `assert_history`. What it checked before is as it was. `Sites`, its `of`, `pairs`, `ridge`, `whole_turn` and `on_the_corner` can be used by the tests beside theirs now.

## What the assembly tests make is also put through the check (P5-30) — 2026-12-27

`Case::make` in `crates/kernel/src/assemble/tests.rs` now hands every body that it
assembles, with its history, to the check before returning: it must pass, with
rays from outside agreeing, or be `VoidResult` where a shell of it is inside out.
Where the history is refused there is nothing to hand over. `numbered_after` in
`assemble/tests/unrelated_ids.rs` is now seen by the other test modules. No
assertion was weakened or removed.

## The tests of a box and a drum share the helpers of the assembly tests (P5-33) — 2026-12-27

In `crates/kernel/src/assemble/tests/history.rs`, the part of `assert_history` that reads a report is now `assert_entries`, so that the report of `run` can be read the same way. It asserts what it did. `tally` and `Tally` there, and the `round_trip` function in `end_to_end.rs`, are visible to the new module. No test, assertion or expected value changed. `round_trip` now calls a new `round_trip_at`, which takes the tolerance; its
own callers still use the test tolerance.

## The check of a box and a drum is shared with two drums (P5-34) — 2026-12-27

In `crates/kernel/src/assemble/tests/box_drum.rs`, the body of `Scene::assert_right` for one operation in one order is now `Scene::assert_result`, which takes the cube that points are asked about in. `assert_right` calls it through `assert_right_about` with the middle of the cube of 8 and a half width of 8, as before, and with one source of random points over the six calls, as before. `Scene` and its fields, `History`, `EXACT`, `fit_off`, `ROUNDING` and `each_call` are visible to the new module. Two messages now name the value that was expected. No test, assertion or expected value changed.

## The round trip and the assembly tests take what boxes end to end need (P5-32) — 2026-12-27

`compare_measures` in `test_bodies::same`, which `round_trip` in `crates/kernel/tests/round_trip.rs` calls, compares no volume or area where the body has no face. It failed there before, as the measure of P5-9 refuses a body with no vertex, and the intersection of two boxes apart is one. The counts are still compared, and they show that the loaded body is empty too. `an_empty_body_survives_the_round_trip` is new.

In `crates/kernel/src/assemble/tests.rs`, what `assert_membership` asks at one point is now `assert_point`, for the new tests to use. It asserts what it did. `assert_checked` asserts one thing more: that the result has the report it was given.

## The corpus of hard cases is read by the tests of `kernel` itself (P5-27) — 2026-12-24

The new unit tests in `crates/kernel/src/locate_solid/tests/corpus.rs` ask about points of one operand of each hard case in the other. The function they test is private to the crate, so they include `crates/kernel/tests/hard_cases.rs` as a module. `Piece`, its `build`, `Case` with its fields `name`, `tol`, `a` and `b`, `corpus`, `rotated` and `placements` become `pub(crate)` there. No case, `#[test]` function, assertion or expected value changed. The eight tests of the file now run twice, once in each test binary.

## Pairs of ellipses and of loops that were refused are answered (P5-36, ellipses) — 2026-12-29

Three tests expected `UnsupportedCurve` for pairs that are solved now. Each is
replaced, in the same file and place, by a test of the same configurations with
their answers, in both orders, under a name that says what they are. The answers
are worked out in each test from the equations of the curves.

| Test that is gone, in `crates/intersect/tests` | Test in its place | What it expects |
|---|---|---|
| `two_different_ellipses_on_a_plane_are_not_solved_yet`, `curve_curve_conics.rs` | `different_ellipses_on_a_plane_meet_where_their_equations_agree` | two touches for radii 8 + 2 tolerances and 4 beside 8 and 4; four crossings for the quarter turn |
| `ellipses_that_are_within_the_tolerance_in_parts_are_not_solved`, `curve_curve_cylinder.rs` | `ellipses_that_are_within_the_tolerance_in_parts_touch_in_each` | a touch in each of the two parts, for sections 1.05 tolerances apart along the axis; none at 1.2, as before |
| `loops_that_do_not_go_round_the_axis_are_not_solved`, `curve_curve_sections.rs` | `loops_that_do_not_go_round_the_axis_meet_where_their_equations_agree` | crossings of the same loops with the sloped section, the level circle and each other: two each, and four for the two ovals, on both cylinders, level and tilted |

The helper `not_solved` gives way to `cross_at`, and `through_section` is new.
Where a loop crosses the sloped section its parameter is held to 1e-5, not 1e-6:
the loop is off the cylinder, so the nearest point in space is not quite the one
square to the surface. Sections 1.2 tolerances apart are still expected not to
meet. No other test changed.

## A contact literal gains its labels (P5-38, labels) — 2026-12-30

`a_touched_stretch_carries_the_larger_tolerance_of_its_end_vertices` writes an
`EdgeContact` out by hand, so it gives the two new fields: all sides
`Outside`, and no faces on one another. What it asserts is unchanged.

## Split faces written out by hand gain their labels (P5-38, table) — 2026-12-30

A split operand now carries the labels of its contact arcs and the pairs of its
faces that are on faces of the other, and an arc carries its labels. Where
tests write these out by hand (three literals in the `split_faces` tests, one in
`split_faces/tests.rs` and two in `split_faces/tests/holes/closed.rs`, `whole` in
`face_groups/tests.rs`, and the literal in
`a_touched_stretch_carries_the_larger_tolerance_of_its_end_vertices`), the new
fields are empty. `an_unsolved_failure_names_the_operand_entities_that_it_has` has one
more row, for the new failure. What each test asserted is unchanged.

## Flush bodies are answered (P5-38, flush) — 2026-12-31

Flat faces that lie on one another with both bodies on one side are not refused
any more. Eighteen test functions change, and no test name is gone.

**The refusal is asked of another pair, or in another place**, in the thirteen
below. In the first eleven the old pair was refused for faces that are flush.
The new one has the same shapes drawn two tolerances short of flush, with
every edge and vertex storing three, which does not widen what counts as
flush, so it is still `EdgeOnFace`. The old pair is in the test named after
it, with its new answer.

- `what_a_step_refuses_hands_the_operands_back` (`assemble/tests/checked.rs`).
  `a_box_flush_in_a_side_of_a_cube_is_joined_to_it`.
- `two_edges_on_one_line_beside_flush_faces_are_still_refused`
  (`assemble/tests/edge_on_edge.rs`).
  `two_edges_on_one_line_beside_flush_faces_are_answered`.
- `a_body_that_is_both_flush_and_stacked_is_refused`
  (`assemble/tests/stacked.rs`).
  `a_body_that_is_flush_and_stacked_gives_the_bodies_counted_by_hand`
  (`assemble/tests/flush.rs`).
- `faces_that_overlap_are_refused_as_an_edge_on_a_face`
  (`edge_contacts/tests.rs`).
  `faces_that_overlap_with_both_solids_on_one_side_are_taken`.
- `a_flush_face_tilted_by_under_the_tolerance_is_refused`, in the same file.
  `a_face_sunk_tilted_by_under_the_tolerance_is_taken`.
- `faces_on_one_surface_are_refused_before_a_choice_is_made`
  (`face_groups/tests/choose.rs`): the four pairs of boxes; the drum on the top
  and the three pairs of drums are as they were.
  `flush_boxes_have_their_vertices_found`.
- `an_edge_in_a_face_is_refused` and
  `an_edge_that_runs_across_a_face_in_its_plane_is_refused`
  (`new_vertices/tests.rs`). `an_edge_of_a_box_sunk_flush_is_no_refusal`.
- `edges_that_share_a_stretch_with_a_face_are_still_refused`
  (`new_vertices/tests/lying.rs`): the drum on the top is as it was.
  `edges_of_a_body_sunk_flush_are_no_refusal`.
- `faces_with_acute_edges_less_than_a_tolerance_apart_are_refused`
  (`new_vertices/tests/near.rs`): the gaps are 1.5 to 2.5 tolerances, under what
  the second wedge stores. `flush_faces_with_acute_edges_that_near_are_on_one_another`
  has the old gaps.
- `flush_and_stacked_bodies_are_refused` (`tests/boolean_refusals.rs`).
  `flush_bodies_are_answered`.
- `the_refusal_of_a_box_and_its_copy_names_the_pair_on_the_left_of_the_edge` and
  `the_refusal_of_a_contact_names_an_edge_and_the_face_that_is_on_the_other`
  (`edge_contacts/tests/labels.rs`) keep their pairs. They ask `refuse_overlap`
  for the refusal of the first contact, which no pair of flat faces gets from
  `edge_contacts` any more. The second also expects `touching_contacts` to take
  the pair.

**An expected answer changes**, in five.

- `assert_touching`, which the twelve `touching_` tests of
  `assemble/tests/end_to_end.rs` run, expects a body that is what the cells have
  for every pair but the unions that touch in a point or along a line.
  `the_relations_that_touch_are_counted_by_what_they_share` pins 7370 bodies and
  232 `NonManifoldResult`, instead of 3380, 232 and 3990 `EdgeOnFace`.
- `the_steps_and_the_check_work_at_the_tolerance_of_the_options`
  (`assemble/tests/checked.rs`): a box half a tolerance under the top is
  subtracted as an open pocket of 11 faces, where it was refused.
- `faces_that_overlap_in_part_are_compared_only_where_they_do`
  (`edge_contacts/tests.rs`): under the tolerance the faces are on one another,
  where the pair was refused.
- `walls_on_one_another_are_not_taken_even_facing_two_ways`, in the same file:
  flat faces with both solids on one side are now taken. The walls are not.
- `faces_that_are_on_one_another_stay_so_however_the_bodies_are_turned`
  (`edge_contacts/tests/labels.rs`): every turned pair is taken.

No test reaches the refusal inside `edge_contacts` any more: only walls on one
another would, and the rims of such bodies are refused earlier.

Apart from the eighteen, checks are only added from the reviews of the stacked
part: the lifted cases of `new_vertices` pin how many vertices they find,
`prisms_that_touch_along_a_line_answer_alike_however_they_are_turned` also
asserts the upright answers, and
`a_point_on_a_face_that_is_not_listed_with_its_own_is_an_error` tries a second
wrong pair.

## Drums on flat faces are answered (P5-38, round) — 2026-12-31

A circle or ellipse edge in a flat face is not refused any more. Five tests
asked for `EdgeOnFace` from such a pair. Each keeps its name and asks it of a
pair that is still refused; the old pairs are answered in other tests.

- `a_drum_flush_with_a_box_is_refused` (`assemble/tests/box_drum.rs`): the same
  three drums, each two tolerances short of flush with a stored tolerance of
  three. The flush ones are in `assemble/tests/drums_on_planes.rs`.
- `drums_with_faces_on_one_surface_are_refused`
  (`assemble/tests/cylinders.rs`): the boss on the top has the radius of the
  drum, so that the two share a whole rim. The narrow boss is in
  `a_narrow_boss_on_the_top_of_a_drum_is_joined`.
- `curved_contacts_are_refused` (`edge_contacts/tests.rs`): a drum over the
  cube that only its stored tolerance keeps in the top, and two equal drums end
  to end with seams that line up and that do not. The two lifted pairs are in
  `a_rim_in_a_flat_face_is_a_contact_where_the_bodies_cross`.
- `faces_on_one_surface_are_refused_before_a_choice_is_made`
  (`face_groups/tests/choose.rs`): the drum on the top is two tolerances over it
  and stores three. The flush drum is answered in `drums_on_planes.rs`.
- `edges_that_share_a_stretch_with_a_face_are_still_refused`
  (`new_vertices/tests/lying.rs`): the drum that stands on the top is two
  tolerances over it and stores three. The old one is in
  `a_drum_that_stands_on_the_top_has_one_new_vertex_at_its_seam`.

Signatures only: two tests of `new_arcs/tests.rs` pass an empty list of rims to
`arcs`, and those that call `keep_off`, in `edge_contacts/tests.rs`,
`face_groups/tests/overlaps.rs` and `assemble/tests.rs`, pass the tolerance. No
expected value of theirs changes. No test name is gone.

## Stacked drums are joined (P5-39) — 2026-12-31

A rim on a rim is now one edge of the result, so nine tests that asked for a
refusal of such a pair asked for an answer that is no longer right. Each keeps
its name and its checks, and asks for the refusal of a pair that is still
refused: one whose walls are on one another. Where a test also checks the
contacts themselves, those checks stay on the old pair. The old pair has a new
test beside it, with its answer worked out by hand. Radii are 2 where none is
given. Each old expectation is `EdgeOnFace`.

- `curved_contacts_are_refused` (`edge_contacts/tests.rs`): drums end to end,
  0 to 4 and 4 to 8, are now 0 to 4 and 2 to 6. Old pair, in
  `drums_end_to_end_are_contacts_on_the_rim_where_the_bodies_cross`: one rim
  contact with the seams in line and two a quarter turn apart, all crossing.
- `drums_that_stand_on_one_another_are_still_refused`
  (`edge_contacts/tests/curved.rs`): the second drum is at height 2, not 4.
  Old pair, in `drums_that_stand_on_one_another_are_contacts_of_the_boolean`:
  contacts that cross.
- `a_rim_on_a_rim_is_one_contact_for_each_stretch`, same file: asks for the
  refusal of the drum from 0 to 3 and one from 0 to 5. The old pair, 3 to 5 on
  top, is answered in `drums_that_stand_on_one_another_are_joined`
  (`assemble/tests/stacked_drums.rs`): union 20 pi and 28 pi, intersection
  empty, differences 12 pi and 20 pi, 8 pi and 16 pi.
- `a_rim_on_a_rim_where_the_bodies_only_touch_is_refused_as_well`, same file:
  the plug reaches from 2 to 4, into the ring's hole. Old pair, plug from 3, in
  `a_plug_on_the_mouth_of_a_ring_only_touches_it`: the union is
  `NonManifoldResult`, the intersection empty, and each difference is its first
  body, 9 pi or 2 pi.
- `arcs_that_overlap_in_two_places_are_a_contact_in_each`, same file: the
  second three-quarter drum is at height 2, not 3. Old pair, in
  `arcs_that_overlap_in_two_places_leave_a_union_that_touches_itself`: the
  union is `NonManifoldResult`, the intersection empty, and the differences are
  9 pi and 15 pi + 12, 6 pi and 12 pi + 8.
- `drums_that_share_a_whole_rim_are_still_refused`
  (`assemble/tests/flush.rs`): the upper drum and the upper ring are at height
  2, not 4. Old pairs, in `bodies_end_to_end_with_a_whole_rim_are_joined`:
  drums, union 32 pi and 40 pi, differences 16 pi and 24 pi; rings of radius 3
  and bore 2, union 40 pi and 90 pi, differences 20 pi and 50 pi; intersections
  empty.
- `a_drum_on_the_mouth_of_an_equal_blind_hole_is_still_refused`
  (`assemble/tests/drums_on_planes.rs`): the plug reaches from 7 to 9. Old
  pair, plug from 8 to 9, in
  `a_drum_on_the_mouth_of_an_equal_blind_hole_only_touches_it`: the union is
  `NonManifoldResult`, the intersection empty, and each difference is its first
  body.
- `drums_with_faces_on_one_surface_are_refused`
  (`assemble/tests/cylinders.rs`): the boss on top with the drum's radius is
  now a short drum flush at the foot. Old pair, in
  `an_equal_boss_on_the_top_of_a_drum_is_joined`, radius 3 and height 10 under
  4: union 126 pi and 102 pi, intersection empty, each difference its first
  body.

A difference that is its first body is checked by its volume and area, not by
its counts.

The same pair has a second test of that name in `assemble/tests/flush.rs`, which
came in from `gpullela/dev`. It changes in the same way: the cap stands from 7
to 10 for the refusal, and the old pair, the cap from 8, is in
`a_drum_on_the_mouth_of_an_equal_blind_hole_only_touches_it` there, for both
seams of the bore and in both orders.

`not_yet_answered` (`assemble/tests/ring_sectors.rs`) is narrower: `EdgeOnFace`
is allowed only for a pair with a wall of one on a wall of the other.

## Rims that run along rims are found (P5-39) — 2026-12-31

Two tests asked the search for contacts to refuse two drums that stand on one
another. The search now finds where their rims run together, and the refusal
comes one step later, from `touching_contacts`, which the boolean calls. Both
keep their names, their bodies, both orders and the fault `EdgeOnFace`. No
answer of a boolean changes.

- `curved_contacts_are_refused` (`edge_contacts/tests.rs`): the two stacked
  pairs, seams in line and a quarter turn apart, ask `touching_contacts`. The
  drum over the cube asks the search as before.
- `drums_that_stand_on_one_another_are_still_refused`
  (`edge_contacts/tests/curved.rs`): asks `touching_contacts`.

## Rims that lie inside walls are found (P5-39) — 2027-01-01

Four tests asked the search for contacts to refuse, or not to see, a circle
edge that lies inside a cylinder's wall of the other body. The search now finds
it, and the refusal comes one step later, from `touching_contacts`, which the
boolean calls. Each test keeps its name. The boolean still refuses every pair
below as `EdgeOnFace`, in both orders and for all three operations. For some of
them it names another edge and face that lie on one another.

- `a_rim_has_stretches_only_in_a_flat_face_that_it_lies_in`
  (`edge_contacts/tests/curved.rs`): in the wall, a rim marked as lying in it
  had 0 stretches and has 1. The old test asks for 0 of the same rim and wall
  where it is not marked so. The old case is in
  `a_rim_has_a_stretch_in_a_wall_that_it_lies_in`, which expects 1.
- `a_rim_that_lies_in_a_wall_is_still_refused`, same file: the same two drums
  were `EdgeOnFace` from the search and are `EdgeOnFace` from
  `touching_contacts` and from the boolean. What the search finds is in
  `rims_of_drums_that_overlap_lie_in_walls`.
- `a_rim_lies_in_a_wall_only_along_its_edges`
  (`new_vertices/tests/lying.rs`): `check_lying` refused the rim at height 2 of
  a wall from 0 to 4 as `EdgeOnFace` and now gives `Ok`. The old test asks for
  that refusal of the same rim where curved edges are not looked for, and of a
  rim at height 4 whose radius is off by the tolerance. The old case is in
  `a_rim_inside_a_wall_is_let_lie_there`, which expects `Ok`.
- `a_rim_partly_along_the_edge_of_a_wall_and_partly_inside_it_is_refused`, same
  file: `check_lying` gave `EdgeOnFace` and now gives `Ok`. The old test has the
  same bodies and all 8 seams, and asks `touching_contacts` and the boolean, in
  both orders, for `EdgeOnFace`. The old case is in
  `a_rim_partly_along_the_edge_of_a_wall_and_partly_inside_it_is_let_lie_there`,
  which expects `Ok`.

## A plug in a hole is answered (P5-39) — 2027-01-01

Walls of one cylinder with one solid on each side are no longer refused. Five
tests asked for a refusal of such a pair. Each keeps its name and asks it of
walls with both solids on one side, which are still refused, and the old pair
is in a new test with its answer.

- `walls_on_one_another_are_not_taken_even_facing_two_ways`
  (`edge_contacts/tests.rs`): the drum's wall with itself is given as facing one
  way, and `lifted` takes the tolerance. The old case, facing two ways, is in
  `walls_that_are_one_are_taken_facing_two_ways`, which expects it to be taken.
  The end of the old name, "even facing two ways", no longer says what it asks.
- `rims_of_a_plug_in_a_hole_lie_in_its_wall` (`edge_contacts/tests/curved.rs`):
  the rims and labels of the plug are checked as before. The refusal is asked of
  a ring inside the plate with its bore on the hole. The old pair, now answered
  in every order and operation, is in `a_plug_in_a_hole_is_taken`, and its
  volumes in `assemble/tests/plugs.rs`.
- `a_rim_on_a_rim_where_the_bodies_only_touch_is_refused_as_well`, same file:
  the plug that reached into the ring's hole is a thin ring that reaches down
  round it. The old pair is in `a_plug_sunk_in_the_mouth_of_a_ring_is_taken`.
- `a_drum_on_the_mouth_of_an_equal_blind_hole_is_still_refused`
  (`assemble/tests/drums_on_planes.rs`): the plug from 7 to 9 is a tube from 7 to
  9 round the hole. The old pair is in
  `a_plug_sunk_in_a_blind_hole_shuts_a_cavity_in`: the union is `VoidResult`,
  the intersection empty, and each difference is its first body.
- The test of the same name in `assemble/tests/flush.rs`: the cap from 7 is a
  tube from 7. The old pair is in `a_cap_sunk_in_a_blind_hole_shuts_a_cavity_in`.

The random ring sweep (`assemble/tests/ring_sectors.rs`) allowed `EdgeOnFace`
for any pair with a shared wall. It now allows it only where the two walls have
both solids on one side, which is a stronger check.

Two tests of the touches inside faces (`assemble/tests/touches_inside.rs`)
asked for a refusal of a pin in a hole of its radius beside a touch. Each keeps
its name and asks it of a thin ring whose bore is on the hole, with both solids
on one side:

- `a_rim_in_a_wall_beside_a_touch_is_refused_as_the_touch`: the expected
  refusals are the same; its touch alone, with a wider hole, is as before.
- `a_refused_touch_names_the_first_touch_with_the_first_operand_first`: the
  block and the ring's outer wall are named. The case of the cube and the drum is
  as before.

The old pin scenes are in `a_pin_in_a_hole_beside_a_touch_is_answered`: where
the pin touches the block the union is `NonManifoldResult`, and else it is a
body; the intersection is empty and each difference is its first body.

## Drums that overlap are answered (P5-39) — 2027-01-02

Walls of one cylinder with both solids on one side are no longer refused. Each
test below asked for `EdgeOnFace` of such a pair. It keeps its name and asks it
of the same pair with the second body's end cut at a lean inside the shared part
of the walls, where the rim is an ellipse, which is still refused. The old pairs
are in new tests with their answers.

- `drums_with_faces_on_one_surface_are_refused`
  (`assemble/tests/cylinders.rs`): old pairs in
  `drums_whose_walls_overlap_are_joined`.
- `a_drum_on_the_mouth_of_an_equal_blind_hole_is_still_refused`
  (`assemble/tests/drums_on_planes.rs`): the tube reaches a unit further down
  before its foot is cut. Old pair in
  `a_tube_sunk_round_an_equal_blind_hole_is_joined`.
- The test of that name in `assemble/tests/flush.rs`, the same way. Old pair in
  `a_tube_sunk_round_an_equal_hole_is_joined_for_either_seam_of_the_bore`.
- `drums_that_share_a_whole_rim_are_still_refused`, same file: the old pairs,
  half their height shared, are in
  `drums_and_rings_that_share_half_their_height_are_joined`.
- `walls_facing_one_way_beside_a_plug_are_still_refused`
  (`assemble/tests/plugs.rs`): the pin's head is cut. Old pair in
  `a_pin_with_a_head_as_wide_as_the_ring_is_joined_to_it`.
- `drums_whose_walls_overlap_are_still_edge_on_face`
  (`assemble/tests/stacked_drums.rs`): old pairs in
  `drums_that_overlap_are_joined` (`assemble/tests/turned_drums.rs`).
- `curved_contacts_are_refused` (`edge_contacts/tests.rs`) and
  `faces_on_one_surface_are_refused_before_a_choice_is_made`
  (`face_groups/tests/choose.rs`): old pairs in
  `drums_and_rings_with_rims_in_walls_that_face_one_way_are_answered`
  (`edge_contacts/tests/curved.rs`),
  `faces_on_one_cylinder_that_face_one_way_are_taken_to_a_choice` and
  `assemble/tests/turned_drums.rs`.
- `drums_that_stand_on_one_another_are_still_refused`,
  `a_rim_that_lies_in_a_wall_is_still_refused`,
  `rims_of_drums_that_overlap_lie_in_walls`,
  `rims_lie_in_a_wall_that_is_off_by_less_than_the_tolerance`,
  `rims_of_a_plug_in_a_hole_lie_in_its_wall`,
  `a_rim_has_a_stretch_in_a_wall_that_it_lies_in`,
  `a_rim_on_a_rim_is_one_contact_for_each_stretch`,
  `a_rim_on_a_rim_where_the_bodies_only_touch_is_refused_as_well` and
  `arcs_that_overlap_in_two_places_are_a_contact_in_each`
  (`edge_contacts/tests/curved.rs`): what they check of the contacts is as
  before. Old pairs in
  `drums_and_rings_with_rims_in_walls_that_face_one_way_are_answered`, and the
  three-quarter drums in
  `arcs_sunk_into_one_another_in_two_places_share_parts_that_touch`: their
  intersection is `NonManifoldResult`, and the other calls give bodies.
- `a_rim_partly_along_the_edge_of_a_wall_and_partly_inside_it_is_refused`
  (`new_vertices/tests/lying.rs`): old pairs in
  `a_rim_partly_along_the_edge_of_a_wall_that_faces_the_same_way_is_taken`.
- `walls_that_are_one_are_taken_facing_two_ways` (`edge_contacts/tests.rs`):
  walls facing one way are refused where they are the tolerance apart, not where
  they are one. `walls_that_are_one_are_taken_facing_one_way` has the old case,
  which is now taken.
- `walls_on_one_another_are_not_taken_even_facing_two_ways`, same file: asks it
  of two walls whose radii differ by the tolerance, in place of one wall with
  itself.

Two tests of the touches (`assemble/tests/touches_inside.rs`),
`a_rim_in_a_wall_beside_a_touch_is_refused_as_the_touch` and
`a_refused_touch_names_the_first_touch_with_the_first_operand_first`, cut the
foot of the thin ring at a lean. The old scenes are in
`a_sleeve_in_a_hole_beside_a_touch_is_answered`: where the ring touches the
block the union is `NonManifoldResult`, and the other calls give bodies.

`caps_of_one_radius_sunk_are_edge_on_face_and_a_smaller_drum_sinks_in`
(`assemble/tests/stacked_rings.rs`) keeps the depth of one tolerance, which is
still refused. Its depth of 300 tolerances, and one of 1 mm, are in
`caps_of_one_radius_sunk_by_more_than_the_tolerance_are_joined`.

The random ring sweep (`assemble/tests/ring_sectors.rs`) no longer allows
`EdgeOnFace` for any pair, which is a stronger check.

## Bodies that stand on one another are answered (P5-38, stacked) — 2026-12-30

Flat faces that lie on one another with one body on each side are not refused
any more. Each test below asked for a refusal of such a pair, keeps its name, and
asks it of a pair that is still refused, with both bodies on one side of the
plane. The old pair is in the test named after it, with its new answer.

- `what_a_step_refuses_hands_the_operands_back` (`assemble/tests/checked.rs`): a
  box flush in a side of the cube. `a_box_beside_a_cube_is_joined_to_it`.
- `a_stretch_shorter_than_the_guard_band_is_refused`
  (`assemble/tests/edge_on_edge.rs`): the length of `1 - 1/1024` tolerances, at
  which the end of the prism is on the side of the cube, is replaced by
  `1 + 1/1024`. `a_prism_that_ends_under_the_tolerance_inside_a_side_is_joined_to_it`.
- `faces_that_overlap_are_refused_as_an_edge_on_a_face`
  (`edge_contacts/tests.rs`): boxes sunk into the cube.
  `faces_that_overlap_with_one_solid_on_each_side_are_taken`.
- `a_flush_face_tilted_by_under_the_tolerance_is_refused`, in the same file:
  wedges and a block sunk into the cube.
  `a_face_that_stands_tilted_by_under_the_tolerance_is_taken`.
- `faces_that_overlap_in_part_are_compared_only_where_they_do`, in the same
  file: the prism goes down into the long box.
  `faces_that_stand_on_one_another_in_part_are_taken`.
- `the_refusal_of_a_contact_names_an_edge_and_the_face_that_is_on_the_other`
  (`edge_contacts/tests/labels.rs`): a body that is both on the top and flush
  inside replaces the box on the top.
- `faces_that_are_on_one_another_stay_so_however_the_bodies_are_turned`, in the
  same file: the same four pairs, but the box on the top is expected to be taken.
- `faces_on_one_surface_are_refused_before_a_choice_is_made`
  (`face_groups/tests/choose.rs`): a box sunk into the top.
  `a_box_that_stands_on_a_cube_has_its_vertices_found`.
- `an_edge_in_a_face_is_refused` and
  `an_edge_that_runs_across_a_face_in_its_plane_is_refused`
  (`new_vertices/tests.rs`): a box and a bar sunk into the top.
  `an_edge_in_the_face_that_its_body_stands_on_is_no_refusal`.
- `edges_that_share_a_stretch_with_a_face_are_still_refused`
  (`new_vertices/tests/lying.rs`): the three blocks on the top are sunk into it.
  `edges_of_a_body_that_stands_on_a_face_are_no_refusal`.
- `faces_with_acute_edges_less_than_a_tolerance_apart_are_refused`
  (`new_vertices/tests/near.rs`): the second wedge is turned down into the first
  and drawn in from its sides.
  `faces_with_acute_edges_that_stand_that_near_are_no_refusal`.
- `flush_and_stacked_bodies_are_refused` (`tests/boolean_refusals.rs`): a box
  flush inside, and a body that is both flush and stacked. `stacked_bodies_are_joined`.

Two expected answers change in place. `assert_touching`, which the twelve
`touching_` tests of `assemble/tests/end_to_end.rs` run, expects a body that is
what the cells have for the 486 pairs that stand on one another, and
`EdgeOnFace` for the 665 flush pairs.
`the_relations_that_touch_are_counted_by_what_they_share` pins 3380 bodies, 232
`NonManifoldResult` and 3990 `EdgeOnFace` instead of 464, 232 and 6906, and now
also the 665 and 486.

`Case::build` of `assemble/tests.rs` takes the step that a subtraction takes, in
`Case::build_for`. No test name is gone.

## Two edges on one line that the bodies cross along are answered (P5-37, two edges as one) — 2026-12-30

Five tests asked for `EdgeOnFace` from pairs that are answered now. Each keeps
its name and its assertions on a pair that is still refused, one whose two
edges lean on one another by twice the angular tolerance where a face is a
cylinder's wall. Each old pair, or one like it, is answered in another test.

- `a_seam_in_a_face_that_it_crosses_is_still_refused` in
  `crates/kernel/src/assemble/tests/edge_in_face.rs` takes a box whose edge
  leans round the drum's wall from its seam. A seam on an edge is in
  `a_seam_on_an_edge_that_it_crosses_gives_the_bodies` of `edge_on_edge.rs`.
- `a_ruling_on_an_edge_of_both_and_a_seam_that_rests_on_a_face_are_refused`, in
  `edge_in_face.rs`, takes the same box in its first half. Its second half is
  as it was.
- `an_edge_of_a_cylinder_wall_in_a_face_that_it_crosses_is_still_refused`, in
  `edge_in_face.rs`, takes the same boxes tilted. The boxes as they were are in
  `an_edge_of_a_half_drum_on_an_edge_that_it_crosses_gives_the_bodies`.
- `a_crossing_stretch_beside_a_touching_one_is_refused` in
  `crates/kernel/src/assemble/tests/touching_edges.rs` takes a half drum and a
  prism in place of the cube and a prism. The same without the lean is in
  `a_crossing_along_two_edges_is_answered_beside_a_touching_stretch`.
- `bodies_that_cross_along_two_stretches_are_refused_by_the_first_of_them` in
  `crates/kernel/src/edge_contacts/tests.rs` takes a half drum and a rhombus in
  place of the cube and a rhombus. A prism that crosses the cube along its own
  edges is in `two_edges_on_one_line_that_cross_give_the_bodies_of_the_cells`.

`an_edge_of_a_wall_that_leans_off_a_flat_face_is_refused` builds its tilted
frame with the new helper `leaning_side`, the same frame as before, and the test
of `sew` in `assemble/tests/touching.rs` passes its new argument. No expected
value changed there, and no test name is gone.

## Straight edges inside a cylinder's wall or beside one are answered (P5-37, edge as arc on walls) — 2026-12-30

Three tests asked for `EdgeOnFace` from pairs that are answered now. Each keeps
its name and its assertions on a pair that is still refused, one that crosses
along an edge of each body, and its old pair is a case of another test with its
new answer.

- `a_seam_in_a_face_that_it_crosses_is_still_refused` in
  `crates/kernel/src/assemble/tests/edge_in_face.rs` takes a box with an edge on
  the drum's seam. The drum with its seam inside a side of a box is in
  `a_seam_inside_the_side_of_a_box_that_it_crosses_is_answered`.
- `an_edge_of_a_cylinder_wall_in_a_face_that_it_crosses_is_still_refused`, in
  the same file, takes boxes moved to have an edge on the half drum's straight
  edge. The old boxes are in
  `an_edge_of_a_wall_inside_a_flat_face_that_it_crosses_is_answered`.
- `bodies_that_cross_along_two_stretches_are_refused_by_the_first_of_them` in
  `crates/kernel/src/edge_contacts/tests.rs` takes a prism with two edges on
  edges of the cube. The drum and the prism are in
  `two_rulings_that_are_crossed_inside_a_wall_are_not_refused`.

`arc_edges/tests.rs` imports `Plane` itself. No test name is gone.

## Edges inside a flat face that the bodies cross along are answered (P5-37, edge as arc) — 2026-12-30

Two tests asked for `EdgeOnFace` from pairs that are answered now. Each keeps its
name and its assertions on an input that is still refused, and its old input is a
case with its new answer beside it.

- `a_crossing_stretch_beside_a_touching_one_is_refused` in
  `crates/kernel/src/assemble/tests/touching_edges.rs` takes a prism that crosses
  an edge of the cube along one of its own edges and touches its side with
  another. The plate with the wedge, and the sunk prism, are now held to the
  quarter cells in
  `a_crossing_stretch_inside_a_face_is_answered_beside_a_touching_one`. The
  union of the plate and the wedge is `NonManifoldResult`.
- `bodies_that_cross_along_two_stretches_are_refused_by_the_first_of_them` in
  `crates/kernel/src/edge_contacts/tests.rs` takes a prism with two rulings of a
  drum's wall. The old pair is in
  `two_edges_that_are_crossed_inside_a_flat_face_are_not_refused`.

The `Case` of `assemble/tests.rs` makes the arcs that are edges too, and three
tests' `SplitFaces` and `ArcEdge` values have the new fields. No expected value
changed with them, and no test name is gone.

## Boxes that share one corner are answered (P5-37, point contacts) — 2026-12-29

`assert_touching` in `crates/kernel/src/assemble/tests/end_to_end.rs`, which the
twelve tests `touching_along_the_axes::a` to `f` and `touching_turned::a` to `f`
run, expected every call on two boxes that touch to be refused as `EdgeOnFace`,
and counted no bodies and six refusals for each pair. It now takes the expected
answer from the relation. For the 8 pairs that share one corner and nothing
else: a body that is what the cells have for the intersection and both
subtractions, and `NonManifoldResult` for the union. For the other 1259 pairs it
is `EdgeOnFace` as before, and every call is still checked by itself. The count
in each part is replaced by
`the_relations_that_touch_are_counted_by_what_they_share`, which pins 8, 108 and
1151 pairs, and so 32 bodies, 16 `NonManifoldResult` and 7554 `EdgeOnFace`. No
test name is gone.

## Boxes that share part of an edge line are answered (P5-37, touching edges) — 2026-12-29

`assert_touching` in `crates/kernel/src/assemble/tests/end_to_end.rs`, which the
twelve tests `touching_along_the_axes::a` to `f` and `touching_turned::a` to `f`
run, now expects for the 108 pairs that share part of an edge line what it
expects for the 8 that share one corner: a body that is what the cells have for
the intersection and both subtractions, and `NonManifoldResult` for the union.
The other 1151 pairs are `EdgeOnFace` as before.
`the_relations_that_touch_are_counted_by_what_they_share` pins 464 bodies, 232
`NonManifoldResult` and 6906 `EdgeOnFace` instead of 32, 16 and 7554.

`edges_that_share_a_stretch_with_a_face_are_still_refused` in
`crates/kernel/src/new_vertices/tests/lying.rs` had among its six boxes the one
on [2, 6] x [8, 12] x [8, 12], which shares part of an edge line with the cube
and only touches it. That box now gives two vertices, in both orders, and is
checked by `a_box_on_part_of_an_edge_line_only_touches_it_and_is_answered`
beside it. The other five are `EdgeOnFace` as before.

Helpers in several test files changed for new parameters: `new_arcs` takes the
contacts (none in the tests of the steps), `assemble` takes them, `SplitFaces`
has a list of touched stretches, and the `Case` of `assemble/tests.rs` passes
on what the boolean passes on. No case or expected value changed with them, and
no test name is gone.

## A plate cut through its hole is split now (P5-25, part 2) — 2026-12-26

A face with holes was refused with `FaceHasHoles`. The second part of P5-25 splits it where chains join its holes to the loop that is split, so one half of a test in `crates/kernel/src/split_faces/tests.rs` changes.

- `a_face_with_holes_is_refused_and_the_wall_of_one_is_split`: the refusal half cut the plate by the plane y = 3, through the hole and the outer edge. It cuts it by y = 7 now, which misses the hole and is still refused. Its assertions are the same, and so are the name and the half about the wall, which keeps y = 3. The old input, with its new answer (split, with the areas of the pieces and the operand untouched), is `a_plane_through_a_hole_and_the_outer_edge_cuts_both_ends_and_the_wall` in `split_faces/tests/holes.rs`, whose first place is the world's.

Two helpers of the same file changed for the new tests, with no case or expected value changed. `Drawn::on`, which `Drawn::new` now calls, draws on a face of any body. `on_cube` takes the parameter of a point on an edge from `parameter_on`, not from its distance to the start, so that it also serves a round edge.

## Holes that no chain touches are placed, and closed curves are split (P5-26) — 2026-12-26

These inputs were refused with `FaceHasHoles`, `NotOnBoundary` or `ClosedAtCorner`, and are split now. Every test keeps its name and its assertions. The half that asks for a refusal gets an input that is still refused, and the old input is a case with its new answer.

In `crates/kernel/src/split_faces/tests.rs`:

- `a_face_with_holes_is_refused_and_the_wall_of_one_is_split`: the plane that misses the hole does so by two tolerances now, and the rim of the hole stores three. The old input, y = 7, is in `a_plane_that_misses_a_hole_leaves_it_on_its_side` (`split_faces/tests/holes/placed.rs`).
- `chains_that_part_no_face_are_errors`: the triangle inside the face gives areas of 2 and 62. `NotOnBoundary` is asked of the triangle with one side that is said to be closed and is not, and, as before, of such a line alone.
- `a_closed_curve_from_one_corner_is_an_error`: the circle from the tip of the triangle gives areas of pi, 16 and 48 - pi. `ClosedAtCorner` is asked of a spline there whose two ends leave in one direction.
- `pieces`, which every split goes through, also checks that there are as many edges as before and the arcs, and that no old edge or vertex is lost. Checks are added only.

In `crates/kernel/src/split_faces/tests/holes.rs`:

- `a_hole_that_is_on_no_chain_of_the_pieces_is_an_error`: each chain now passes a hole at half the tolerance. The four old drawings on two holes, with their areas, are `holes_beside_each_kind_of_chain_stay_where_they_are`, and the old one on one hole is `a_hole_with_a_chain_of_its_own_goes_with_it`, both in `split_faces/tests/holes/placed.rs`.
- `a_plane_through_two_holes_cuts_the_ends_in_two`: the second plane misses the first hole by two tolerances, and the rim stores three. The old input, x = 10, is `a_plane_through_one_hole_leaves_the_other_on_its_side`.
- `chains_along_a_grid_give_the_pieces_that_counting_squares_gives`: the drawings are the same. Those that gave `NotOnBoundary` or `HasHoles` are now compared with the areas that counting squares gives, as the others were. Each of the three kinds must still come up ten times.

## A test of a point that is not finite says that it has a neighbour (P5-22, part 2) — 2026-12-25

`a_point_that_is_not_finite_is_reported_before_any_fault_is_judged` in `crates/kernel/src/new_vertices/tests.rs` is now `a_point_that_is_not_finite_beside_another_is_reported_before_any_fault_is_judged`. The old name said more than the test shows: the error comes first only because the point has a neighbour to be compared with. A point on its own is reported when its vertex is made, after the chains are judged. Only the name changed.

## Either of two places on an ellipse that are as near serves (P5-22, part 2) — 2026-12-25

`locate_in_face` gave `AmbiguousNearest` for a point with two places of an elliptic edge as near, and now places it. In the unit tests of `crates/kernel/src/locate_solid`:

- `a_crossing_that_cannot_be_placed_in_its_face_is_not_passed_over` crossed the long axis of an elliptic end, which can now be placed, so it no longer reached the code it is there for. It crosses the middle of a round spline rim in the top of a cube instead. Its assertions are unchanged. The crossing that it used has its own test, `a_crossing_on_the_long_axis_of_an_elliptic_end_is_placed`.
- A comment in `a_cylinder_cut_at_an_angle_has_the_points_of_its_closed_form` said that such a point near the end is an error. Only the comment changed.

## Rings are built now (P4-25) — 2026-12-24

A full turn of a profile clear of the axis was refused with `RevolveError::ClearOfAxis`. P4-25 builds it, so these tests in `crates/kernel/tests/revolve_boundaries.rs` change. The profiles and the angles are the same.

- `a_full_turn_and_one_ulp_either_side`: the full turn of the washer is a body with 4 vertices, 6 edges, 4 faces and 6 loops. One ulp less and one more are refused as before.
- `a_full_turn_of_an_edge_as_far_from_the_axis_as_the_linear_tolerance`: at the tolerance and just over it the rectangle is a ring whose inner wall has that radius. Under it, nothing changed.
- `a_profile_that_meets_the_axis_at_one_point_has_no_full_turn`: with its tip at the tolerance and just over it, the triangle is refused as `UnsupportedSide` for its slanted side, which was behind `ClearOfAxis` before.
- `errors_say_what_is_wrong`: no call gives `ClearOfAxis` any more, so the test takes the message from the variant itself. The message is the same.

In `crates/kernel/tests/round_trip.rs`, `round_trip` is now `round_trip_unmeasured`, which is new, and then the comparison of volume and area. It asserts what it did before. The independent measure of the area of a revolved spline does not finish in its 60 s, so rings of splines use the first part alone, and the kernel's own volume. In that directory some helpers are `pub`, for `revolve_ring.rs` and `revolve_ring_boundaries.rs` to share.

The example of revolved bodies in docs/usage.md and `crates/kernel/src/lib.rs` also turns its first rectangle all the way, for a ring with 4 faces and a volume of 16 pi. The quarter turn and the cylinder are as they were.

`every_revolved_solid_is_the_right_way_out` in `crates/kernel/tests/right_way_out.rs` now also turns the sections clear of the axis all the way, and the closed splines of `revolve_ring.rs`, so rings are inverted and checked too. Cases are added only.

## The round trip holds bodies to PR #89's rule (P4-32) — 2026-12-27

The comparison that `round_trip` and `round_trip_unmeasured` make moved from `crates/kernel/tests/round_trip.rs` to `test_bodies::same`, so that other crates' tests can use it. No test or expected value changed. What every test that calls them now checks is different:

- Stricter: vertex positions, splines of edges and faces, and markers of collapsed sides are compared bit for bit; other curves, surfaces and p-curves within 1e-12 of the largest length in the body (at least 1 mm), where the linear tolerance was allowed before. The kind of each shape, the domains of curves, surfaces and p-curves, the number of each kind of entity and that no ID is free to be given out again are compared too. `moved_geometry_is_reported_by_each_sampled_check` passes unchanged, but its two cylinders differ in their domains, so for surfaces it no longer shows that points are sampled; `a_moved_plane_with_the_same_domain_is_told_apart` and `an_analytic_shape_of_another_radius_is_told_apart` in `crates/test-bodies/tests/same.rs` do.
- Looser, for one case: two spline p-curves may be less than the import tolerance apart, ten times the linear tolerance, since they may have been fitted (docs/plan.md, P4-32). The limit was the linear tolerance.

## The revolution tests' helpers take spline sides and poles (P4-26, part 1) — 2026-12-24

No expected value of an earlier test changes. These helpers in `crates/kernel/tests/` do, so that `revolve_poles.rs` and `revolve_poles_boundaries.rs` can share them:

- `revolve.rs`: `Axis::place` gives a point's height along the axis and its distance from it. `revolve_ring.rs` had that as a function of its own.
- `revolve_ring.rs`: `integral_along` adds up every edge of the profile, where it took the one edge of a closed spline. For one edge it gives what it did. `assert_area` and `swept_area` are `pub`.
- `revolve_on_axis.rs`: `check_valid` is now `check_valid_with` with no poles. With some, that many halfedges have to have a marker. `named` and `face_named` are `pub`.

The example of revolved bodies in docs/usage.md and `crates/kernel/src/lib.rs` also makes a ball from half a circle. What it had is as it was.

## Spline sides are built in part turns and in rings (P4-26) — 2026-12-26

Three tests in `crates/kernel/tests/` expected `RevolveError::UnsupportedSide` for profiles that P4-26 builds now. They keep their names, and each profile and angle stays as a case. A body that is built is checked with `validate()`, the geometric check, its counts, and its volume by Pappus's theorem (`check_part` and `check_ring` of `revolve_spline_sides.rs`, which are `pub` now).

- `a_side_of_another_kind_is_refused` (`revolve_boundaries.rs`): the washer with a bulging outer wall, turned 1 radian, has 8 vertices, 12 edges, 6 faces and a volume of 152/15. The slanted line and the circle are refused as before.
- `a_closed_spline_by_a_full_turn_and_one_ulp_either_side` (`revolve_ring_boundaries.rs`): half a turn is built, with 2 vertices, 3 edges and 3 faces. One ulp less than `TAU` is `CapsTooClose`, one ulp more is `ExceedsFullTurn`, and 0 and NaN are `InvalidAngle`.
- `other_curved_sides_have_no_full_turn` (same file): the lens of two parabolas, the washer with a bulging wall and the closed spline with a crease are rings now, with volumes of `16 TAU`, `152/15 TAU` and `16 TAU`. The circle is refused as before. The name now holds for the circle only.

`backwards` and `check_markers` in `revolve_poles.rs` and `assert_flux` there are `pub`, for `revolve_spline_sides.rs`.

## A spline side next to a cylinder is built (P4-26a) — 2026-12-26

Six tests in `crates/kernel/tests/` expected `RevolveError::UnsupportedSide` for a spline next to a cylinder, which is built now. They keep their names, and each profile and angle stays as a case. Where a name says "refused" it is no longer true of these profiles. The other assertions are as before. **Provisional until the owner agrees.**

- `a_spline_beside_a_cylinder_is_refused` (`revolve_poles_boundaries.rs`): the bullet and the turned-over cup are built, with 3 vertices, 4 edges and 3 faces, a fitted rim, and a volume of `15.6 TAU`. The shouldered case is as before.
- `a_spline_beside_a_cylinder_is_refused_in_a_part_turn_and_in_a_ring` (`revolve_spline_sides.rs`): both are built, pass the geometric check, and have their counts, genus, two fitted rims and volume.
- `a_profile_end_as_far_from_the_axis_as_the_linear_tolerance` (`revolve_poles_boundaries.rs`): at the tolerance and one ulp over, a ring with a cylinder of that radius is built. Its counts, radius and rims are checked.
- `a_part_turn_of_a_profile_end_as_far_from_the_axis_as_the_linear_tolerance` (`revolve_spline_sides.rs`): the same for a part turn, with the geometric check.
- `a_profile_end_near_a_tilted_axis` (`revolve_poles_boundaries.rs`): the end just over the tolerance, on 50 tilted axes, is built. The geometric check, counts, radius, rims and the named side are checked.
- `a_short_edge_on_the_axis_beside_the_sides_of_splines` (`revolve_poles_boundaries.rs`): with a wall beside the spline, the sides are built, so the edge on the axis just under the tolerance is now what is refused: `Side` with `ExtentBelowTolerance` of that length, at its own position, 4.

Edit (2026-12-28): the owner approved #436 on 2026-12-26, and the first pick of that
PR was these changes, so they are no longer provisional.

## The check of the guide's kernel examples covers two of them (P4-22) — 2026-12-23

In `crates/kernel/tests/usage.rs`, the helper `guide_example` takes the heading to look under, so that the new `the_guides_extrusion_example_is_the_crates_doctest` can share it. `the_guides_report_example_is_the_crates_doctest` passes its own heading and asserts what it did before.

## Extruded profiles with holes are built now (P4-23) — 2026-12-24

`a_profile_with_holes_is_refused` in `crates/kernel/tests/extrude_boundaries.rs` expected `ExtrudeError::Holes`, with the right count, for a profile with one or two holes, before any fault of the vector. P4-23 builds such a profile. In the same place, with the same profiles, is now `a_profile_is_not_refused_for_its_holes`: with none, one and two holes a good vector gives a solid and a sheet, and a zero vector is refused as it is without holes.

That the holes are really built is checked in `crates/kernel/tests/extrude_holes.rs`, above all by `every_plate_goes_every_way_as_a_solid`, `every_plate_goes_every_way_as_a_sheet`, `the_genus_is_the_number_of_holes`, `areas_of_straight_plates`, `the_area_of_a_leaning_plate_with_flat_walls` and `the_wall_of_a_round_hole_is_a_cylinder_that_faces_its_axis`. The test that is also called `a_profile_with_holes_is_refused` in `crates/kernel/tests/revolve_boundaries.rs` is unchanged: a revolution still refuses holes.

In `crates/kernel/tests/extrude.rs`, `check_sides`, `check_capped` and `check_sheet` go over the edges of every loop of the profile, and expect a loop in each cap, or an open shell, for each hole. For a profile without holes, which is every one that used them before, they assert what they did, with the same expected values and limits. Some helpers are `pub`, for `extrude_holes.rs` to share.

The example of extruded bodies in docs/usage.md and `crates/kernel/src/lib.rs` has a hole of 1 by 1 mm in its rectangle now, so its volume is 55 and not 60, and it checks the numbers of the eight sides and not only that there are four.

## The extrusion tests' checks take any move of the profile (P4-24) — 2026-12-23

In `crates/kernel/tests/extrude.rs`, `check_sides` took the vector of the extrusion. It now takes a `Move`, which says where a point and a direction of the profile end up and which way it sets off, so that the tests of revolved solids can use the same checks. The part of `check_solid` that looks at the caps is now `check_capped`, for the same reason, and some helpers are `pub`. For an extrusion the move adds the vector to a point and leaves a direction alone, so every extrusion test asserts what it did before, with the same expected values and limits.

In `crates/kernel/tests/usage.rs`, `the_guides_revolution_example_is_the_crates_doctest` is new and the others are unchanged.

## Helpers of the p-curve boundary tests are shared (S7, part 4) — 2026-12-24

In `crates/fit/tests/pcurve_boundaries.rs`, the helpers `tol`, `range`, `xy_frame`, `plane` and `x_line`, and the types `OpaqueCurve` and `OpaqueSurface`, are `pub(crate)`, for the new `pcurve_fit_boundaries.rs`. Every test there asserts what it did before.

## The count of fit rounds leaves out the runs that hold a p-curve inside (S7, part 5) — 2026-12-24

In `crates/fit/tests/pcurve_fit.rs`, the helper `rounds`, which splits what a fit asks its map for into rounds, keeps only the runs of 9 or more parameters, the fewest that a round asks for. `fit_pcurve` now asks the map again where a p-curve is at an edge of its surface's domain, to hold it inside, and `rounds` counted those short runs as rounds, so `a_p_curve_that_leaves_the_surface_between_samples_is_given_more` failed. The assertions and expected values of the tests that use the helper are as before. Some helpers and types there are `pub(crate)`, for the new `pcurve_domain_edge.rs`.

## A test's cylinder goes on past the ends of its path (S7, part 5) — 2026-12-24

In `crates/fit/tests/pcurve_fit.rs`, the path of `a_curve_whose_speed_jumps_gets_samples_only_where_its_error_is` starts at `u = 0`, where the domain of its cylinder started too. The map works that out with an arc tangent, and with some maths libraries it is an ulp below 0. That is outside, so the fit was an error there. The cylinder now goes from -1 to 5 in `u`. The curves, the requests and the assertions are as before, and each fit takes as many samples as it did.

## A plane needs no map to fit a p-curve to (S7, part 6) — 2026-12-25

`fit_pcurve` now works out `(u, v)` itself on a plane and on a cylinder. In `crates/fit/tests/pcurve_fit_boundaries.rs`, `the_errors_come_in_order` expected `NoParameterMap` for a plane without a map. It now expects that for a flat spline surface, from the new helper `unit_square`, and also that a wrong degree comes first there. Its other cases are as before.

In `crates/fit/tests/pcurve_domain_edge.rs`, the helper `checked_at` is `pub(crate)`, for the new `pcurve_without_a_map.rs`. In `crates/topology/tests/fitted_pcurve_on_the_edge.rs`, two tests and their helpers are new, and the others are as before.

## Revolved profiles with an edge on the axis are built now (P4-24, part 2) — 2026-12-23

Part 1 refused an edge less than the linear tolerance from the axis, and every full turn. A profile with an edge that near is built now, on a part turn and on a full one, so the first three of these tests in `crates/kernel/tests/revolve_boundaries.rs` expect a body where they expected an error, and the last two expect another error or message:

- `an_edge_as_far_from_the_axis_as_the_linear_tolerance`: just under the tolerance, and closer, the caps share the edge, with 6 vertices, 9 edges and 5 faces. At the tolerance and just over it, nothing changed.
- `an_edge_with_one_end_as_far_from_the_axis_as_the_linear_tolerance`: its last case, with both ends under the tolerance, is that body too. The cases with one end under it are refused as before.
- `a_profile_across_the_axis_is_refused`: an edge past the axis by a little less than the tolerance is on it, so the body is built. At the tolerance and beyond, it is refused as before.
- `a_full_turn_and_one_ulp_either_side`: the error is `RevolveError::ClearOfAxis`, which replaces `FullTurn`, since full turns with an edge on the axis are built now.
- `errors_say_what_is_wrong`: the message for that error says that it is about a profile clear of the axis. The example of a `Side` error is an edge with one end on the axis, since one with both ends there is no longer an error.

`an_edge_just_inside_the_linear_tolerance_of_a_tilted_axis` and the other new tests in that file add to these. In `crates/kernel/tests/revolve.rs`, the closure that moves the start of a line's domain is now the function `starting_at`, and there and in `extrude.rs` some helpers are `pub`, for `revolve_on_axis.rs` to share.

## A slanted line revolves into a Cone (P4-27, part 1) — 2026-12-26

P4-8 gave a slanted line a spline surface, and `revolve_solid` refused it. It is a `Cone` now, so tests that asked for the spline or the refusal ask for the cone. Every test keeps its name. These changes are provisional until the owner approves them.

In `crates/construct/tests`:

- `revolve_line.rs`: `kind_of` names a `Cone`, and `a_cone_satisfies_the_cone_equation_and_collapses_only_at_the_apex` samples the cone over its own domains, with the same equation and bound. `a_cone_is_the_turn_spline_by_the_line_spline_with_v_the_lines_parameter` keeps every assertion on the spline, which it now gets from `revolve_spline` of the same line, and also asks that the cone has the same point for each angle and parameter.
- `revolve_line_boundaries.rs`: a line is a `"Cone"` where it was a `"Spline"`. An end under the tolerance from the axis now also has its distance as the `deviation`, since the apex is put on the axis. A half circle is still a spline.

In `crates/kernel/tests`:

- `revolve_boundaries.rs`, `a_side_of_another_kind_is_refused`: the slanted profile is built, with its counts and volume. The circle is still refused.
- The same file, `a_profile_that_meets_the_axis_at_one_point_has_no_full_turn`: the full turn is still `TouchesAxis`. The part turn, and both turns of the tip that is clear of the axis, are built where they were `UnsupportedSide`. Each body that is built has `validate()`, the geometric check, its cones, its counts and its volume by hand. The clear tip is at the linear tolerance, one ulp over and 1e-12 of it over, by a full turn and by 4 radians.
- The same file, `errors_say_what_is_wrong`: the message of `UnsupportedSide` comes from an arc, since a slanted line has none.
- `revolve_spline_sides.rs`, `a_part_turn_across_a_gap_from_a_spline_to_a_line_beside_the_axis`: in one case with a loose profile the line from 1e-3 to the axis was `UnsupportedSide`. It is a cone now, and the fit of the spline's p-curve refuses the 4e-3 gap to it, as next to a cylinder.

Edit (2026-12-28): the owner approved #440 on 2026-12-26, and the first pick of that
PR was these changes, so they are no longer provisional.

## An arc revolves into a Sphere or a Torus (P4-27, part 2) — 2026-12-26

P4-8 gave an arc a spline surface, and `revolve_solid` refused it. It is a `Sphere` or a `Torus` now, so tests that asked for the spline or the refusal ask for those. Every test keeps its name and its inputs. These changes are provisional until the owner approves them.

Two kinds of arc that `revolve_circle` accepted, as spline surfaces, are refused now. Both are `TorusReachesAxis`, as docs/plan.md asks of a tube that reaches the inner part, and still not `ProfileCrossesAxis`:

- An arc that is not about a centre on the axis and gets to the linear tolerance from it or nearer, or past it by less than that.
- An arc whose centre is the linear tolerance or more past the axis, however far the arc itself is from the axis. The gently bulged side of a barrel is such an arc: 3 mm from the axis at its ends and 4 mm at its belly, it can have a radius of 5 mm about a centre 1 mm past the axis.

`revolve_solid` refused every arc before, so it takes nothing back. Given as a spline, from `NurbsCurve::from_circle`, the barrel's arc is turned by `revolve_spline` and built by `revolve_solid`. `a_barrel_about_a_centre_past_the_axis_is_refused_however_far_the_arc_is` and `a_barrel_about_a_centre_past_the_axis_is_built_only_as_a_spline` are new and show both.

In `crates/construct/tests`:

- `revolve_circle.rs`: where a test looked at the spline, at its net or its knots, it now does so on `revolve_spline` of the circle's own spline, with every assertion it had. The arc that passes 0.05 mm from the axis is left out there, since as a spline it is refused. The tests of points, equations, collapsed sides, seams, moves and mirror images run on the exact surface as well, and `v_is_the_circle_splines_parameter_and_the_angle_map_relates_it_to_the_angle` also asks that both have the same points. `the_map_refuses_a_circle_angle_outside_the_circles_domain_and_takes_both_ends` has the torus's own `v` for the two ends, and not the spline's.
- The same file: `an_arc_whose_interior_is_within_the_tolerance_past_the_axis_is_accepted` and `an_interior_nearest_point_at_minus_the_tolerance_crosses_and_just_above_does_not` ask for `TorusReachesAxis` with the distance where the arc was accepted. The first one's name now holds only for the test for crossing the axis.
- `revolve_line_boundaries.rs`: `an_arc_whose_interior_minimum_is_minus_the_tolerance_crosses_and_one_ulp_above_does_not`, `an_arc_whose_end_is_the_minimum_is_judged_the_same_way` and `an_arc_whose_corner_crosses_but_whose_curve_does_not_is_accepted_as_a_circle_only` change in the same way. The last one also has an arc clear of the axis, which is accepted. `an_arc_with_its_ends_on_the_axis_has_both_sides_collapsed` asks for a `"Sphere"`, and that the spline has the same collapsed sides.

In `crates/topology/tests/collapsed_bodies.rs`, `spline_sphere` makes its surface with `revolve_spline`. It is the same surface.

In `crates/kernel/tests`:

- `revolve_boundaries.rs`, `a_side_of_another_kind_is_refused`: the disc about a point of the axis is refused for its angle and then for crossing the axis, not for being a circle.
- The same file, `errors_say_what_is_wrong`: the quarter of a disc is built, with `validate()`, the geometric check, its counts and its volume by hand. The message of `UnsupportedSide` comes from a wall that leans too far.
- The same file, `a_profile_that_meets_the_axis_at_one_point_has_no_full_turn`: the tips clear of the axis are turned about the reversed axis as well, which makes the remade cone's `z` the other way. This only adds checks.
- `revolve_ring_boundaries.rs`, `other_curved_sides_have_no_full_turn`: the circle clear of the axis is built, with the same checks and its volume by hand.

Edit (2026-12-28): the owner approved #444 on 2026-12-27. Its first pick was the
tests that now expect a sphere or a torus, and its second the arcs that are now
refused, so these changes are no longer provisional.

## A fitted surface keeps a pole (case S2 of the fitting corpus) — 2026-12-24

`least_squares_surface` now holds a side of the grid that is one point, so case S2 in `crates/fit/tests/corpus_hard_inputs.rs`, three quarters of a hemisphere, has new answers. `s2_a_pole_is_not_kept_and_its_normal_points_inwards` recorded wrong ones. The new `s2_a_pole_is_kept_and_the_normal_beside_it_points_outwards` has the right ones:

| What | It was | It is |
|---|---|---|
| The control points of the pole's side | 1.7584e-3 apart in `x`, at `z` = 0.99929 | All of them the pole |
| The largest miss | 3.5531225934755425e-2 | 3.5600316560898855e-2 |
| The normal at the pole | Defined, `z` = -0.99960 | `UndefinedNormal` |
| The normal beside the pole | Not checked | At least 0.9996 along the outward one |

The largest miss is a little larger because holding the side leaves the fit less to choose from. Both misses were worked in exact rationals, apart from the crate. The new test also runs on the pole that `cos(pi / 2)` leaves spread by 6e-17, which only had its parameters checked before, and with three knots, where the miss is 5.199974971803874e-3.

No old assertion is lost. `s2_a_pole_is_not_kept_and_its_normal_points_inwards` keeps its name and its checks of the old answers, with the same values and tolerances, but now makes the surface from `least_squares_surface_control_points`, which still holds no side. Its checks of the parameters are now in the new test. No other existing test changed.

Added with the surface cases (2026-12-25): `keeping_a_pole_can_take_another_knot` in `crates/fit/tests/grid_pole.rs` asked for the knots 1/8 and 1/2 along `u`. The cap there is its own mirror image in `u`, so 1/2 and 7/8 are as good, and a maths library whose sines differ in the last bit can pick them. It now accepts either pair, and also checks that there is no knot along `v`. The rest of the test is as before.

## New right answers for the curve cases of the fitting corpus — 2026-12-24

Four curve cases in `crates/fit/tests/corpus_hard_inputs.rs` stated a right answer that was wrong, or more than was asked for. Their comments are reworded. No recorded number was removed, changed or loosened, and every old assertion is still made.

| Test | The right answer was | It is | Why |
|---|---|---|---|
| `c1_uneven_spacing_overshoots_whatever_the_exponent` | Between `y` = 0 and `y` = 1 | Between two neighbours only forward, and within a quarter of their distance from the line between them | A curve that promises to stay in the range of its points has to stop at the tip of a hairpin |
| `c2_points_a_hair_apart_are_fitted_by_centripetal_and_refused_by_chord_length` | Both points are fitted | The caller merges them first | The direction between two points closer than the tolerance is noise, and a curve through both follows it |
| `c3_a_hairpin_overshoots_its_turn_by_a_fixed_fraction` | Not beyond `x` = 1, and `y` in [0, `h`] | As the first | At (1, 0) `x` would be greatest and `y` least, so both derivatives would be 0 and the curve would stop |
| `c3_a_corner_in_dense_data_takes_many_knots_at_degree_3` | One knot repeated three times | Within the tolerance at every point. A caller who wants the corner fits each side and joins them | That is what an approximation is asked for |

The first also records how far the curves go in `x` now. New tests beside these check the new answers: with `interpolate_curve_local` for uneven points and the hairpin, with the two points merged, and with the corner fitted as two sides. They also record what a point a hair away does to each curve.

The tests share new helpers for the points and the curves, with the same input as before. `assert_promises` in `crates/fit/tests/local_interpolation.rs` is now `pub`, so that the corpus can use it. No other existing test changed.

## New right answers for the surface cases of the fitting corpus — 2026-12-24

Three surface cases in `crates/fit/tests/corpus_hard_inputs.rs` stated a right answer that was wrong, or left out what a caller can do. Their comments are reworded. No recorded number was removed, changed or loosened, and every old assertion is still made.

| Test | The right answer was | It is | Why |
|---|---|---|---|
| `s1_geometric_spacing_is_exact_with_its_own_parameters_and_poor_with_centripetal_ones` | The exact surface | The nearest one for the parameters that it is given | That is what a fit on given knots promises. A caller who needs a tolerance asks for one |
| `s3_lines_a_hair_apart_across_a_knot_are_refused_by_the_rank_check` | The two lines determine the surface | They are refused under the documented limit, with the direction named | So close together, the rounding of the data decides the surface |
| `s4_a_cone_tip_makes_the_residual_rise_with_more_knots` | The largest residual does not rise with more knots | The sum of squares does not rise. The largest residual may | Only the sum is promised. The comment also said that no budget reaches 1e-9, but 13 knots each way do |

The first now also checks which line has the largest miss, and that the surface is the nearest one, by a sum that does not use the solver. The last also asks again after the stop, with what was reached as the tolerance. New tests beside these check the rest:

- `s1_a_tolerance_is_met_at_the_grid_lines_and_not_between_them`: `approximate_surface` on the same data.
- `s3_over_the_limit_rounding_in_the_data_still_moves_a_control_point`: a closed form for how far.
- `s3_a_tolerance_is_met_where_no_knot_goes_between_the_lines_or_at_degree_1`: two ways past near lines.
- `s3_a_step_between_near_lines_makes_the_surface_swing_with_no_error`: a closed form for how far, where the fit stops and why, and the two lines merged.
- `s3_two_near_lines_that_agree_can_still_stop_the_fit_and_one_line_does_not`: equal heights on both lines at degree 2.
- `s3_two_near_lines_that_agree_can_make_the_surface_swing_at_degree_3`: the same at degree 3, and the gap from which on the rank check stops it.
- `s4_one_more_knot_each_way_lowers_the_sum_of_squares_and_raises_the_largest`: all 64 ways to add a knot in each direction.
- `s4_thirteen_knots_each_way_go_through_every_point`: a budget of 12 and of 13.

Some of these tests share new helpers for the misses, the limits, the interior knots and the grid of case S3, with the same input as before. The only other existing test that changed is `keeping_a_pole_can_take_another_knot`, listed above with case S2.

## The nightly report finds its own issue — 2026-12-26

The report job no longer reads the variable `NIGHTLY_ISSUE`, so the tests of
`.github/workflows/scripts/test_scripts.py` that run it changed. The value
`vars.NIGHTLY_ISSUE` is gone from them. Their made-up `gh` now answers the
search for the issue with issue 7, so
`test_only_a_night_whose_commit_has_the_tag_closes_the_issue` expects
`issue close 7` instead of `issue close 1`. No assertion was weakened or removed.
New tests cover the search for the issue and its creation.

## Crossing drums have their curves fitted — 2026-12-27

`drums_that_cross_and_need_a_fitted_curve_are_an_unsupported_pair`
(`crates/kernel/src/new_arcs/tests.rs`, from P5-23) used drums of radius 2 and 1
whose axes cross. P5-15 fits the curves of that pair, so it is no longer refused.
The test keeps its name and its checks, and its thin drum now has a radius of
half the tolerance, on which no curve is fitted. It is made at a finer tolerance,
since a drum thinner than its tolerance cannot be made. The old pair has a new
test beside it, `drums_that_cross_have_three_arcs_on_one_side_and_one_on_the_other`.

## Touches inside both faces are answered — 2027-01-01

P5-41 lifts the refusal of faces that touch along a line inside both. Tests that
pinned that refusal on such a pair keep their names and their checks on a pair
that is still refused, and the old pair has a new test with its worked-out
answer.

| Test | Old claim | New claim, and where the old pair went |
|---|---|---|
| `cylinders::parallel_walls_that_touch_are_refused` | Drums of radius 3 and 2, from heights 0 and 3, and drums of radius 3 and 1.5 one in the other, are `TangentContact` | The first pair is now level, from height 0, where their rims touch. The old one is `parallel_walls_that_touch_from_outside_are_answered`. The second is unchanged |
| `cylinders::parallel_walls_near_each_other_touch_under_the_tolerance` | Both pairs, with gaps under the tolerance either way, are `TangentContact` | The outside pair is level there. At the old heights each gap is checked to give: union `NonManifoldResult`, intersection empty, each less the other itself. At exactly the tolerance the outside pair is level too, and the old heights are `drums_outside_each_other_by_exactly_the_tolerance_give_a_right_body`: there the last bit can now give the body of the touch, which the old check of the lens volume did not take. The rest is unchanged |
| `new_vertices::tests::a_circle_that_touches_a_face_is_a_tangent_contact` | A drum that lies on a cube is refused with its seam on top, to the side and below | With its seam on top or to the side it now starts at the cube's side, so that a rim touches the top on an edge. The old places are `a_circle_that_touches_inside_a_face_is_a_new_vertex`. The seam below is unchanged |
| `new_vertices::tests::a_tangent_contact_names_the_entity_of_the_first_operand_first` | The names come in the order of the operands, on a drum with its seam on top | The drum has its seam below, where it is still refused |
| `tangent_oracle::a_touch_and_one_under_the_tolerance_are_still_refused` | Every scene at gaps of 0 and half the tolerance is `TangentContact` | The scenes of part 3 are left out, and are in `a_touch_inside_both_faces_is_answered_by_the_table`. "Drums one above the other" was marked part 3 and touches at one point: it is marked 4 and stays refused |

In `edge_contacts/tests/curved.rs`, `new_vertices/tests/lying.rs` and
`new_vertices/tests/near.rs` only how two functions are called or their results
taken apart changed. No test was removed.

## Touches on a seam or an edge are answered — 2027-01-02

P5-41 lifts the refusal of a touch whose line is on, or near, a straight seam or
edge. Tests that pinned that refusal on such a pair keep their names on a pair
that is still refused, and the old pair has a new test with its worked-out
answer. The new tests are in `assemble/tests/touches_on_a_seam.rs` unless
another place is named.

| Test | Old claim | New claim, and where the old pair went |
|---|---|---|
| `boolean_refusals::walls_that_touch_are_refused` (public) | Drums side by side from heights 0 and 3, the wider with its seam on the line, are `TangentContact` | The drums are level, with their seams clear of the line. The old pair is `boolean_refusals::walls_that_touch_along_a_seam_are_answered`: its union is `NonManifoldResult` |
| `edge_in_face::a_ruling_on_an_edge_of_both_and_a_seam_that_rests_on_a_face_are_refused` | A drum that rests on a cube on its seam is `TangentContact` | The cube has a hole whose rim comes up to the line. The old pair is `edge_in_face::a_drum_that_rests_on_its_seam_only_touches_the_cube` |
| `edge_contacts::a_wall_along_a_face_on_another_surface_is_tangent` | A seam along the top of a cube, its wall touching the top, is `TangentContact` | The drum leans out of the top by 2^-9, so that the two do not touch over its height. The old pair is `a_drum_that_rests_near_its_seam_only_touches_the_cube` |
| `edge_contacts::a_tangent_wall_at_a_contact_with_faces_on_one_another_is_not_labelled` | A box flat on a slab with a rounded edge is `TangentContact` | The box leans by 2^-8, which the check takes as on the top only at an angular tolerance of 2^-6: the round does not touch it. The old pair is `a_flat_box_on_a_slab_with_a_rounded_edge_joins_it` |
| `new_vertices::tests::a_circle_that_touches_a_face_is_a_tangent_contact` | Its third drum, whose seam lies on the cube, is refused | That drum ends at the cube's side, its seam off the top. The old one is `new_vertices::tests::a_drum_that_rests_on_its_seam_has_new_vertices_at_the_seams_ends` |
| `new_vertices::tests::a_tangent_contact_names_the_entity_of_the_first_operand_first` | The names come in the order of the operands, on a drum with its seam below | A drum that rests on the top at one point of its rim. The old drum is in the test above |
| `touches_inside::a_seam_in_the_band_beside_the_line_is_still_refused` | A seam 0.1 and 0.9 bands from the line is refused, and 1.1 bands is answered | The drum is flush with the cube at both ends, and all three are refused. The old drums, at more places, are `a_drum_that_rests_near_its_seam_only_touches_the_cube` |
| `touches_inside::a_seam_or_a_second_touch_that_is_not_solved_is_still_a_tangent_contact` | Drums in a step's inner edge and in a slab, 4 long with a seam near a line, are refused | The drums are flush with both sides. The old ones are `a_drum_with_its_seam_by_one_of_two_lines_is_answered` |
| `flush_random::chains_of_boxes_and_drums_on_shared_planes_agree_with_their_operands` | 4 `GuardBandViolation`, 3 `NonManifoldResult`, 16 `TangentContact`, 169 bodies | 0, 4, 8 and 180. One chain (seed 2) takes another path from its first step, where a box's edge lies on a touch line: that step is `a_box_whose_edge_lies_on_a_touch_line_only_touches_the_drum` |

## The crates are named rcad-<crate> — 2026-12-28

The integration tests, examples and doctests of each renamed crate now name it
`rcad_<crate>`, and one unit-test alias in `crates/kernel/src/lib.rs` does too.
Only the crate's name changed in them.

In `.github/workflows/scripts/test_scripts.py`,
`test_a_file_selects_the_tests_of_its_own_module` expects the package's name
(`rcad-nurbs`), not the folder's, and
`test_the_sweeps_run_every_crate_and_fail_with_nextest` compares the sweeps'
`-p` list with the names in the manifests, not the folders. Both check what they
checked before. New tests cover the publish set-up and the filter's names. No
test was removed: the list of Rust test names is the same before and after.

## The README's links are absolute — 2026-12-28

`readme_map_matches_the_progress_table` in
`crates/topology/tests/progress_map.rs` expects the score badge and the two
treemaps at their full `raw.githubusercontent.com` addresses on `main`, where it
expected relative paths, which a package page cannot show. It still names the
same three files in the same places, so it checks as much as before. The new
`package_contents` tests check that no link in the README is relative.
