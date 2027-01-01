# Plan

Task queue. Pick the next unchecked task whose dependencies are all checked.
At most three open PRs at once.

Every task is sized for a **20-30 minute review**. If a task grows past that
while working on it, split it and open two PRs rather than one large one.
Review throughput is the binding constraint on this project — a task that
can't be reviewed properly is worse than a task not done.

Implement from `docs/design.md` and the papers it cites. Do not copy code
or comments from other CAD kernels. Their design *rationale* is fair game
and often valuable — restate it in your own words in `docs/adr/`
with attribution when it informs a choice here.

---

## Phase 1 — scaffolding, primitives, structure

- [x] **1. Cargo workspace and CI.**
  Workspace with `numeric`, `geometry`, `topology` crate stubs (empty,
  compiling). CI runs `cargo fmt --check`, `cargo clippy -- -D warnings`,
  and `cargo test` on every push. Add `cargo-deny` with an allowlist of
  permissive licences only (MIT, Apache-2.0, BSD, ISC, Unicode) so a
  copyleft dependency fails the build.
  _Depends on: nothing._

- [x] **2. `numeric`: `Tolerance`.**
  Per-entity tolerance value (not a global constant — see design doc,
  Tolerance model). Defaults: `1e-5` mm linear, `1e-11` rad angular.
  Comparison helpers (`is_zero`, `eq_within`, `is_parallel`). Phase 1 backs
  these with plain `f64` comparisons; call sites must not care.
  Document the dynamic range and the 100x guard band in rustdoc.
  _Depends on: 1._

- [x] **3. `geometry`: `Curve` and `Surface` traits.**
  Trait signatures only, no implementors. Must include
  `derivatives(u, order)` / `derivatives(u, v, order)` supporting at least
  order 2, plus `evaluate`, `normal` (surfaces), parameter domain, and
  bounding box. Getting derivative order right here is the whole point of
  doing traits before implementors.
  _Depends on: 1._

- [x] **4. `geometry`: `Line` and `Plane`.**
  First trait implementors. Unit tests for evaluation, derivatives, normals,
  bounding boxes, and behaviour outside the parameter domain.
  _Depends on: 2, 3._

- [x] **5. `geometry`: `Circle`/`Arc` and `Cylinder`.**
  The curved primitives. Cylinder introduces a **seam** (parameter space
  wraps in u) — decide and document in the PR whether seams are represented
  explicitly (OpenCascade-style) or avoided (ACIS-style). This decision
  outlives the task, so record it in `docs/adr/`.
  _Depends on: 4._

- [x] **6. `topology`: arena storage and halfedge types.**
  Generational-index arenas (one per entity type) for `Vertex`, `HalfEdge`,
  `Edge`, `Loop`, `Face`, `Shell`. Two decisions to make explicitly and
  record in `docs/adr/`: whether `Edge` is a distinct arena type or
  folded into `HalfEdge.twin`, and whether p-curves live on `HalfEdge`
  directly or in a side table. No operations yet — structure only.
  _Depends on: 1._

- [x] **6a. `geometry`, `topology`: 2D curves for p-curves.**
  A curve type in a surface's (u, v) parameter space, which `Curve` cannot
  express because it is 3D only. 2D point and vector types, a trait with
  domain, evaluation and derivatives to at least order 2, and line and
  circle implementors: enough for every edge of the box and the cylinder
  (tasks 12 and 13). Decide whether a p-curve must share its 3D edge curve's
  parameterization, and record it in `docs/adr/`. Attach p-curves to
  halfedges where task 6 decided they live. Tests check that p-curves mapped
  through `Plane` and `Cylinder` land on the matching 3D curves within
  tolerance, including both sides of the seam.
  _Depends on: 5, 6._

- [x] **7. `topology`: stable IDs.**
  Persistent IDs assigned at creation, never reused or renumbered, mapped
  to and from arena handles. Separate from generational indices — see
  design doc, Storage and identity. Small task, but it must land before
  anything starts handing out references to geometry.
  _Depends on: 6._

- [x] **8. `topology`: Euler operators, part 1.**
  `MVFS` (make vertex-face-shell) and `MEV` (make edge-vertex), plus their
  inverses. These are the minimum needed to begin building anything. Unit
  tests assert the Euler-Poincaré invariant holds after every operation.
  _Depends on: 6, 7._

- [x] **9. `topology`: Euler operators, part 2.**
  `MEF` (make edge-face) and `KEMH` (kill edge, make hole), plus inverses.
  Completes the set needed for closed solids with holes.
  _Depends on: 8._

- [x] **10. `topology`: `validate()`.**
  Euler-Poincaré check, twin reciprocity, loop closure, consistent winding,
  no dangling handles, and **transitivity of coincidence** (see design doc
  — if A≈B and B≈C but A≉C, the body is invalid). Tests use hand-built
  valid and invalid structures, including a deliberately non-transitive one.
  _Depends on: 2, 9._

**11. Serialization round-trip.**
`serde` JSON for topology + geometry. Debug/test format only — no
stability guarantee, documented as such so it doesn't accrete
compatibility obligations. Split in two to keep each review small:

- [x] **11a. Geometry records.**
  A record per curve and surface kind that saves its constructor inputs and
  rebuilds through the constructor. JSON round-trip tests.
  _Depends on: 4._

- [x] **11b. Body records.**
  Save and load a body by stable ID, using 11a for its geometry. Round-trip
  tests: build → serialize → deserialize → `validate()` → compare.
  _Depends on: 10, 11a._

- [x] **12. Construct a box.**
  Build a box (8 vertices, 12 edges, 6 faces) purely through Euler
  operators — no direct handle manipulation. `validate()` it, round-trip it
  through JSON. First end-to-end proof the stack composes.
  _Depends on: 11b._

- [x] **13. Construct a cylinder.**
  Same, but exercising curved geometry: two planar caps, one cylindrical
  lateral face, circular edges, and the seam from task 5. This is the task
  that actually tests whether the `Surface` trait boundary holds up.
  _Depends on: 5, 12._

**14. Near-degenerate test corpus.** Split in two, because phase 1 had no
orientation predicate for the corpus to exercise:

- [x] **14a. `numeric`: `f64` orientation predicates.**
  `orient2d` and `orient3d` over plain `f64`, as the crate layout in the
  design doc describes for phase 1, with the signature phase 2 keeps.
  _Depends on: 13._

- [x] **14b. The corpus.**
  Near-collinear, near-coplanar, and near-coincident inputs, recorded as
  tests with their current (phase 1, `f64`) behaviour documented — including
  the cases that fail. This is the regression target phase 2 has to fix, so
  it must exist before phase 2 starts rather than being written to match
  whatever phase 2 produces.
  _Depends on: 14a._

---

## How phases 2 and 3 run

At the owner's direction, for the alpha push:

- **In parallel.** A task can start as soon as every task it depends on is
  merged into the development branch with CI passing. Independent tasks run
  at the same time, each in its own worktree and PR. The three-open-PR limit
  still applies.
- **Bundled.** Closely related tasks may go in one PR, as listed below. A
  bundle checks each of its tasks' boxes.
- **Broken on purpose.** After a bundle merges, a breaker pass attacks it
  before anything that depends on it starts. The breaker works like a manual
  QA tester trying to break the kernel through its public API:
  - hostile and malformed input: NaN, infinities, subnormals, `f64::MAX`;
  - empty, duplicate and coincident data;
  - extreme scales, and values exactly at every documented threshold;
  - degenerate geometry;
  - long random sequences;
  - records edited by hand;
  - using the API in orders it doesn't expect.
  It reports only what it can reproduce. Each finding becomes a fix with a
  test, or a recorded limit, before dependent work starts. (This is about
  kernel correctness, not security.)

Bundles and the order they can start in. Bundles in the same wave can run in
parallel:

| Wave | Bundles | Needs |
|---|---|---|
| 1 | Phase 2: 15. Phase 3: 21 + 22, 23 (owner input), then 23a | Phase 1 |
| 2 | Phase 2: 16, then 17 + 18. Phase 3: 24 | 15; 21 |
| 3 | Phase 2: 19, 20. Phase 3: 25 + 26, and 30 | 16, 18; 22, 24 |
| 4 | Phase 3: 27 + 29, and 31 | 25; 25, 30 |
| 5 | Phase 3: 28, and 32 | 23a, 26, 27; 31 |
| 6 | Phase 3: 33 | 27, 32 |

Phase 3's waves can run alongside phase 2's only if the owner allows phase 3
to start early. The owner allowed it on 2026-12-12.

---

## Phase 2 — exact arithmetic

Expanded at the end of phase 1 from design.md and what phase 1 found:

- Nothing in the kernel calls `orient2d` or `orient3d` yet.
- `Tolerance`'s helpers are handed values already computed in `f64`, such as
  a length or an angle. Swapping their internals cannot make those exact,
  because exactness needs the coordinates the value came from.
- The corpus in task 14b asserts phase 1's answers. So each exact predicate
  must land in the same PR as the corpus update it causes.

Coincidence, unlike orientation, is a distance against a tolerance. It can be
decided exactly from the coordinates, but it stays non-transitive, so
`validate()` still has to check transitivity.

- [x] **15. Settle phase 2's scope in design.md.** _Decision; docs only._
  design.md says phase 2 changes only the comparisons behind `Tolerance` and
  `validate()`, with no call-site changes. It also says no `f64` epsilon
  comparison that decides topology survives phase 2. Given the findings
  above, both cannot hold. Propose wording that says:
  - orientation signs and vertex coincidence become exact, computed from
    coordinates;
  - extent, parallelism and full-turn checks stay tolerant `f64` comparisons,
    as tolerant modeling of geometry.
  The decision entry records the rejected alternative: `Tolerance` as the only
  seam. design.md is protected, so the wording needs approval before the PR.
  _Depends on: 14b._

- [x] **16. `numeric`: exact orientation predicates.** _Decision._
  Make `orient2d` and `orient3d` exact. Choose between:
  - the `robust` crate (MIT OR Apache-2.0, a port of Shewchuk's adaptive
    predicates), which design.md names; and
  - our own implementation from Shewchuk's paper, given the near-dependency-free
    rule.
  Record the one rejected. Keep the signature; `None` remains only for
  non-finite input. Keep the tests at every scale from task 14a.
  In the same PR, update `crates/numeric/tests/degenerate.rs`: every recorded
  phase 1 answer becomes the exact one, and any that doesn't is a finding to
  document, not a test to adjust. (`incircle`/`insphere` belong with
  tessellation, not here.)
  _Depends on: 15._

- [x] **17. `numeric`: exact coincidence.**
  A predicate that decides from coordinates, exactly, whether two points are
  closer than the linear tolerance: the sum of squared differences against
  the tolerance squared, without rounding. It is strict `<`, as now. `numeric`
  does not know `Point3`, so it takes coordinates. Test at the tolerance,
  one ulp either side, and across the model range, using the exact checker in
  `crates/topology/tests/degenerate.rs` as the oracle. If task 16 builds its
  own expansion arithmetic, reuse it.
  _Depends on: 15._

- [x] **18. Use exact coincidence in `validate()` and `Line::between`.**
  Both decide whether two points coincide, and they must agree. In the same
  PR, update `crates/topology/tests/degenerate.rs` to the exact answers. The
  3-4-5 body, recorded as wrongly rejected, should now validate. The
  transitivity check stays.
  _Depends on: 17._

- [x] **19. Audit the remaining `f64` comparisons.**
  List every comparison in `geometry` and `topology` that decides something,
  and record in `docs/adr/` which side of task 15's line each falls on:
  exact predicate, or tolerant modeling and why. Fix any that should have
  moved. Docs plus small fixes; if a fix is large, split it out as its own
  task.
  _Depends on: 16, 18._

- [x] **20. Check loop winding in `validate()`.** _Decision._
  design.md says `validate()` checks consistent winding. It only checks that
  an edge's two sides run opposite ways (a deviation flagged in PR #48). This
  task is the kernel's first caller of an exact orientation predicate. Outer
  loops should run counter-clockwise about the face's outward normal, and
  holes clockwise, judged in the face's (u, v) space.
  - **Decision first:** how a face knows its outward side. Either the
    surface's normal always points out of the solid, as the box and cylinder
    tests build it, or a face carries a sense flag, as Parasolid's do. Record
    the rejected one.
  - **Split** if checking curved p-curves (`Circle2`) makes it more than one
    review.
  _Depends on: 16._

Not phase 2, noted so they aren't lost:
- KFMRH, the Euler operator that makes a through-hole, belongs with the first
  construction that needs a genus above zero.
- Checking that p-curves match their 3D curves within tolerance is tolerant
  modeling, not exact arithmetic.
- Simulation of Simplicity waits for intersection curves, as design.md says.

---

## Phase 3 — NURBS and fitting

Decomposed at the end of phase 1, at the owner's request, from
[drafts/phase-3.md](drafts/phase-3.md) and eight research reports. Two notes
on that:
- This is earlier than the rule below allows, so re-check sizes and
  dependencies against the code once phase 2 is done.
- For the push to a working alpha, the owner has waived the 20-30 minute
  review limit for now. These tasks are larger than phase 1's: each is still
  one coherent change with its own tests.

Every task names an oracle that shares no code with the implementation. Papers
and books cited by the research were recalled from memory, not opened, so check
each against the text before it is cited in `docs/adr/`.

Neither `nurbs` nor `fit` depends on `topology` or on phase 2. The owner
allowed phase 3 to start before phase 2 finishes (2026-12-12).

### Groundwork in `geometry`

- [x] **21. Breaks and undefined normals.** _Decision._
  - **Breaks.** Shapes are continuous, but splines may have breaks in a
    derivative at knots. Add default trait methods for:
    - derivatives from a chosen side;
    - listing parameters where a shape is not twice differentiable.
  - **Undefined normals.** One shared rule for when a surface normal is
    undefined rather than poorly conditioned. Research showed that the angle
    between `S_u` and `S_v` is useless for this: it stays 90° all the way into
    a sphere's pole. So the rule is a magnitude test,
    `|S_u × S_v| ≤ (tol / L) · max|S_u| · max|S_v|` over the face. On a 1 m
    sphere it marks the pole region at `sin v ≤ 1e-8` and not at `1e-6`.
  - **Curve tangents.** Where the derivative passes through zero, use
    one-sided limits rather than reporting a missing tangent.
  - Record the rejected alternative: an angle-based test.
  _Depends on: phase 1._

- [x] **22. Shared shape checks that work for splines.**
  The contract checks use a fixed finite-difference step (`1e-5`) and limit
  (`1e-6`), which fail a correct spline at a knot where `C'''` jumps.
  - Scale the step and the limit to the shape.
  - Check each smooth piece separately, using task 21's break list.
  - Move the checks to an unpublished test-support crate, so `nurbs` can use
    them.
  This changes existing tests: log it in test-changes.md and flag it.
  _Depends on: 21._

- [x] **23. Where NURBS records live.** _Decision; owner input._
  Records are a closed enum per trait in `geometry` (PR #33). A downstream
  `nurbs` crate can't add a variant. The options:
  - put the NURBS types in `geometry`, as a module rather than a crate;
  - move the record enums to a crate above both;
  - reopen PR #33's rejected open registry.
  Expensive to reverse: saved data depends on it.
  **Decided by the owner:** move the record enums to a crate above both, and
  make `nurbs` a crate. design.md's crate layout gives the reasons and the
  rejected options. Task 23a does the move.
  _Depends on: phase 1._

- [x] **23a. Move records to a `records` crate.** _Decision._
  - New crate `records`, over `geometry`, holding `CurveRecord`,
    `SurfaceRecord`, `Curve2Record`, `RangeRecord` and `FrameRecord`, their
    `build`, and the `serde` feature.
  - Replace each shape trait's `record()` with `as_any()`. `records` turns a
    `&dyn Curve` and the like into a record by downcasting to the types it
    knows. Shapes it doesn't know have no record, as now.
  - `topology` saves and loads through `records`.
  - **Oracle:** the JSON fixtures in `crates/topology/examples/data/` and the
    record round-trip tests must pass with the bytes unchanged. Moved tests
    are logged in test-changes.md.
  - **Decision:** downcasting rather than a visitor trait. Record the
    rejected one.
  - Before task 28, so NURBS records are added to `records` from the start.
  _Depends on: 23._

### `nurbs`: curves

- [x] **24. Knot vectors, curves and evaluation.** _Decisions._
  - **Crate and `KnotVector`:** validation, span lookup, multiplicity.
  - **`NurbsCurve`:** construction, and de Boor evaluation of a point.
  - **Basis-function values,** which fitting needs.
  - **Decisions,** each recorded with the rejected alternative:
    - control points and weights stored as a pair, not pre-multiplied;
    - weights strictly positive; a negative weight takes a curve outside its
      control points, which breaks bounding boxes;
    - knots a flat list, compared exactly, never rescaled (a p-curve shares
      its edge's parameter), with interior multiplicity at most the degree;
    - clamped ends only, with other forms converted on input;
    - degree at most 25, as OpenCascade allows;
    - a bound on knot magnitude, since `MAX_ANGLE` covers angles only.
  - **Oracles:**
    - polynomials in closed form;
    - the exact rational arc in drafts/phase-3.md. Its control points are
      `(1,0)`, `(1, tan φ/2)`, `(cos φ, sin φ)` with weights `1, cos φ/2, 1`;
      state them in the test.
    - Basis functions sum to 1, and agree with de Boor.
    - Each span lookup is tested at, just below and just above every knot.
  _Depends on: 21._

- [x] **25. Curve derivatives, `impl Curve`, and `NurbsCurve2`.**
  - **Rational derivatives** by the quotient-rule recurrence, to the existing
    cap of 16. Research measured order-2 errors of about 1e-13 or better with
    weight ratios up to 1:1e4, and orders up to 16 stay near 1e-15 on the
    arc. So no degree-based cap: rational derivatives never vanish.
  - **`NurbsCurve2` for p-curves:** a separate public type over a private
    shared core. Rejected: one generic public type, which would let a
    parameter-space curve pass for a model-space one.
  - **Oracles:** the closed-form arc derivatives to order 16, and the shared
    checks from task 22.
  _Depends on: 22, 24._

- [x] **26. Knot insertion, splitting and restriction.**
  - Insert knots, with shape and derivatives unchanged.
  - Split a curve, and restrict it to a sub-range by inserting knots:
    trimming never adds a separate domain field.
  - Convert unclamped input to clamped.
  - **Oracle:** the pieces match the original at equal parameters.
  _Depends on: 25._

### `nurbs`: surfaces

- [x] **27. Surfaces: construction, evaluation, derivatives, normal.**
  - `NurbsSurface` with separate degrees and knots in u and v, and
    non-square control nets.
  - Partial derivatives to the cap.
  - The normal under task 21's rule, and `impl Surface`.
  - **Oracles:**
    - the product of two exact arcs, a rational biquadratic patch of a sphere
      whose partials are products of closed forms;
    - on that sphere, `S·S_u = 0` and `S_u·S_u + S·S_uu = 0`;
    - a collapsed side, at the pole;
    - the shared checks.
  _Depends on: 25._

- [x] **28. Surface operations and records.**
  - Curves at constant u or v.
  - Surface knot insertion.
  - Records and JSON for curves, p-curves and surfaces, as task 23 decides.
  - **Oracles:**
    - an isoparametric curve equals the surface along its line;
    - shape is unchanged by insertion;
    - knots, points and weights come back bit for bit.
  _Depends on: 23a, 26, 27._

- [x] **29. Measuring G2 across a boundary.**
  The sampled maximum mismatch in normal curvature between two surfaces along
  a shared boundary, from one-sided second derivatives. Phase 4's lofts need
  it to prove G2.
  - **Oracles:** two halves of one sphere match; a sphere against a cylinder
    of the same radius mismatches by a known amount.
  _Depends on: 27._

### `fit`

- [x] **30. Crate, parameters and solver.** _Decisions._
  - **`FitTolerance`,** its own type. Rejected: reusing `Tolerance`, since fit
    error and coincidence are different concerns.
  - **Parameterization:** a caller-chosen exponent `a` in `[0, 1]`, with
    presets uniform (0), centripetal (½) and chord length (1). Default:
    centripetal. In research on uneven spacing, chord length overshot the
    data's extent by 424% and centripetal by 6%.
  - **Banded least squares by Givens QR.** Rejected: normal equations. On
    nearly singular data they gave 27% coefficient error without any flag;
    QR gave about 1e-8.
  - **Rank check:** `min|Rᵢᵢ| / max|Rᵢᵢ|`, an error below `1e-12`. Test just
    above and below it, on matrices with known singular values.
  - **Schoenberg-Whitney check,** by greedy earliest match, reporting the
    failing basis function. Research found that "every span has data" is
    neither necessary nor sufficient, while the greedy check matched a rank
    test in every case.
  _Depends on: 24._

- [x] **31. Curves through and near points.**
  - A least-squares curve for given knots and parameters, in 2D and 3D.
  - Interpolation.
  - Prescribed end derivatives as vector constraints, reusable on control-point
    rows for lofts.
  - **Oracles:**
    - a known spline is recovered from its own samples;
    - interpolation passes through every point;
    - end tangents and curvatures are exact.
  _Depends on: 25, 30._

- [x] **32. Curve approximation to a tolerance, and shared knots.** _Decision._
  - **Approximation:** insert a knot at the worst residual and solve again.
    Stop at:
    - the tolerance (success);
    - a knot budget;
    - when progress stalls;
    - or a Schoenberg-Whitney failure.
    A tolerance not met is an error, not a flag.
  - **The error claim:** exact at data points, with a Bézier flatness bound
    between them. Rejected: Dierckx's smoothing factor, a sum-of-squares
    budget that can't promise a maximum error.
  - **Several curves on shared knots,** for lofts.
  - **Oracle:** the error is checked densely between points, in tests only.
  _Depends on: 31._

- [x] **33. Surfaces from point grids, and the hard-input corpus.**
  - A least-squares surface for given knots.
  - Surface approximation to a tolerance.
  - A corpus of hard inputs: uneven spacing, near-duplicates, near-cusps.
    Each is recorded with its current answer, as in task 14b.
  - **Oracle:** a known surface is recovered from its own samples.
  _Depends on: 27, 32._

### Deferred, with reasons
- **To phase 4.** Degree elevation, knot removal, reversal, making loft
  sections compatible, exact `Line`/`Circle` to NURBS, and corresponding
  points across sections. Fitting takes its degree from the caller, so only
  lofts need elevation. Research recommends elevation by Bézier
  decomposition, then knot removal, which is easiest to review now that ends
  are clamped.
- **To phase 4, as owner decisions:**
  - how a collapsed boundary is represented (drafts/phase-3.md Q2);
  - whether faces are always split at creases (Q4).
- **To phase 5.** Fitting a p-curve at its edge's parameter.

---

## STEP track

STEP support has been removed and is not on the current roadmap.

---

## Shared tracks — before and alongside phase 4

Work that phase 4, and later phase 5, build on. design.md has the rules:
Tolerance model, Topology representation, Topology construction
and Geometry layer. These tasks run beside phase 3's. Each has to finish before the first
task that names it, not before phase 4 as a whole.

- **Labels.** These tasks keep the labels of their drafts (B1, T1, S3), instead of
  continuing the numbers, so that a task and its draft can be compared. `P4-*` and
  `P5-*` are phases 4 and 5, below. Labels not found here are in
  [drafts/tracks.md](drafts/tracks.md) and [drafts/phase-5.md](drafts/phase-5.md). A draft's task isn't in the queue until it
  is in this file. Where a draft and this file differ, this file holds.
- **Order.** 23a is done, so B1 is next in `topology`: B1 to B4, then T1, T2 and S3
  run one after the other, because they change the same files. S0, S2, G3, G5 and
  X2 can start at any time, and P6-1 follows S0. S7 follows task 32.
- **Left in the drafts for now:** several shells and voids (V1, V3), import
  repair, the rest of mass properties (M2), and queries.

### B. Free halfedges and body kind

Today every edge has two halfedges and each belongs to a face, so a surface with a
boundary edge can't be stored. Open surfaces are built as two-sided sheets, and
the old export rule guessed (`is_sheet`) that a shell is
open when all its faces lie on one plane or one cylinder. design.md has the count
with boundaries, where `B` is the number of boundary cycles.

- [x] **B1. A halfedge may have no face.** _Decision._
  - `HalfEdge` stores one value: either "on a face", with its loop and
    p-curve, or "free". `parent_loop()` and `pcurve()` return `Option`.
  - No behaviour changes: nothing can make a free halfedge yet. This PR is the
    type change and its callers, so that B2 is only about the rules.
  - **Decision:** one enum. Rejected:
    - two separate `Option`s, which could disagree;
    - no twin on a boundary edge, which breaks `twin()` for every caller;
    - a loop with no face round the hole, which makes `Loop::face` optional
      and creates and destroys a loop ID whenever a boundary splits or joins.
  - **Oracle:** every existing test passes with only accessor calls changed,
    and the JSON fixtures are byte for byte the same. Log the test
    changes in test-changes.md.
  - Breaking change to `topology`'s public API; flag it.
  _Depends on: 23a (to avoid a conflict, not for anything in it)._

- [x] **B2. Free halfedges in records and `validate_structure()`.**
  - **Records:** `HalfEdgeRecord`'s loop and p-curve become optional and are
    left out when absent, so existing JSON is unchanged. One without the other
    is a load error.
  - **Rules**, each with its own fault naming the entity:
    - following `next` from a free halfedge stays on free halfedges and closes;
    - a free halfedge's twin is on a face (two free halfedges would be a wire);
    - at most one free halfedge starts at a vertex. Two mean that two sheets
      touch at a point, which is non-manifold;
    - the count above.
  - **Oracles,** all hand-written records with counts worked out by hand: a
    square (`B=1`), an annulus of two faces (`B=2`), a tube with both ends
    open (`B=2`), a box with one face missing (`B=1`), and a Möbius strip,
    which must be refused because its halfedges can't be paired in opposite
    directions.
  - **Boundaries:** zero, one and two free halfedges at a vertex: zero and one
    pass, two fail.
  _Depends on: B1._

- [x] **B3. Operators that remove and add a face at a boundary.** _Decision._
  - `remove_face`: the face goes, and its outer loop becomes a boundary cycle.
    `F−1, L−1, B+1`.
  - `cap_boundary`: the inverse. It takes the new face's geometry and one
    p-curve per halfedge, in order.
  - Refused, with a typed error and the body unchanged:
    - a face with inner loops or a lone-vertex loop;
    - the only face of a shell;
    - on its own, a face beside an edge that is already free, or with both
      sides of one edge (a seam): the edge would be left as a wire;
    - a face whose removal leaves a vertex with two free halfedges.
  - **What phase 5 will meet.** Dropping a group of faces one at a time hits
    the last three refusals: each inner edge of the group becomes free on both
    sides, and the last face has no neighbour. So there is a third operator,
    `remove_faces`, which takes a set of faces, removes them with the edges and
    vertices used by nothing else, and frees the rest. It handles faces with
    holes and may remove a whole shell. If what is left falls apart, each
    connected part becomes its own shell. The single-face form is the case of
    one face. If the review is too long, the set is a second PR, before phase
    5 tries it.
  - The existing operators refuse a corner or halfedge on a boundary by name.
    Adding faces outward from a boundary is not needed by any task yet.
  - **Decision:** a pair that removes and adds one face. Rejected: creating
    free edges one at a time, which passes through states that fail
    `validate_structure()`.
  - **Oracles:** counts by hand for a box losing one, then an opposite, face,
    then two neighbours and their shared edge together; a cylinder losing its
    side face, which takes its seam with it and leaves two shells; remove then
    cap gives back the same structure up to new face and loop IDs;
    the random operator chains in `tests/euler.rs` gain both operators, with
    the count checked in the test rather than by `validate()`.
  _Depends on: B2._

- [x] **B4. Body kind.** _Decisions._
  - `BodyKind { Solid, Sheet }`, non-exhaustive, on `Body`. A new body is a
    solid; `Body::set_kind` changes it. In records, left out for a solid, so
    existing JSON is unchanged and old bodies load as solids.
  - `validate()` reports a solid with a free edge and names the edge.
    `validate_structure()` doesn't, so a solid can be built face by face.
  - A sheet's outward side is its front, as `same_sense` gives it.
  - **Decision:** the kind is stated, and the boundary is computed; neither
    is inferred from the other. Rejected: inferring the kind from free edges,
    which turns a solid with a gap into a sheet without a word.
  - **Decision:** a sheet with no free edge is allowed.
  - **Oracle:** the truth table kind × boundary, on the hand-written records
    of B2. One free edge is the boundary case: a solid fails with exactly one.
  _Depends on: B3._

- [x] **B7. One-sided sheet fixtures.** _Changes expected values._
  - The `square_sheet` example, its JSON fixtures, and `usage.md`
    become one-sided sheets with one face. Keep the old JSON as a test that
    earlier files still load.
  - A two-sided sheet stays legal in `topology`: it is what the Euler
    operators pass through. It is no longer how a finished sheet is stored.
  - `is_sheet` and `can_enclose_alone` stop choosing the shell type.
  - Changes expected values in existing tests: log in test-changes.md, flag.
  - **Oracle:** counts of the new sheet by hand; the old JSON still loads.
  _Depends on: nothing._

### T. Tolerance on vertices and edges

The code has one `Tolerance` passed in by the caller, and
`ImportedBody::tolerance` for a whole imported body.

- [x] **T1. Storage, setters and records.** _Decisions._
  - `Vertex` and `Edge` each hold an optional linear tolerance in mm. None
    means the session's. The value used is the larger of the two.
  - `Body::set_vertex_tolerance` and `set_edge_tolerance` take a positive
    finite value, or `None`.
  - In records, left out when absent: existing JSON is unchanged.
  - Operators: a new entity has none; splitting an edge copies its value to
    both pieces; merging entities keeps the larger.
  - A helper in `numeric` gives a `Tolerance` with at least a given linear
    value. `coincident` is unchanged and still exact: the larger of two `f64`s
    is one of them, so there is no rounding, and the test is symmetric.
  - **Decision:** linear only. Rejected: a whole `Tolerance` per entity, since
    nothing uses a per-entity angle.
  - **Decision:** fields on the entities. Rejected: a side table, which can
    fall out of step with the arena.
  - **Oracle:** hand-written JSON with and without the field.
  - **Boundaries:** zero, the smallest positive `f64`, infinity, NaN. A value
    equal to the session's and one just below it both act as the session's.
  _Depends on: B4._

- [x] **T2. Checking with mixed tolerances.** _Decisions._
  - **Comparison.** Two vertices are compared at the larger of their
    tolerances. A vertex and the end of an edge's curve are compared at the
    larger of the vertex's and the edge's. Strict `<`, as `coincident` is now.
  - **Growth limit.** A named constant in `numeric`, provisionally **10** times
    the session tolerance, well inside the 100x guard band. A value `<=` the
    limit passes; above it, `validate()` reports the entity. Checked before
    coincidence. "Session tolerance" here is the one passed to `validate()`:
    the tolerance of the model being worked on. Provisional until tried on real
    imported files.
  - **Transitivity.** Unchanged in meaning: if A meets B and B meets C, then A
    must meet C, each pair at its own larger tolerance. So a loose vertex that
    reaches two tight, distinct vertices is a fault, and the fault names the
    loose one. Two loose vertices can be fine where two tight ones would not.
  - **`check_coincidence` (PR #91).** Its counting argument is about a graph
    and still holds. Three things change:
    - vertices are merged by position *and* tolerance, not position alone;
    - the grid's cell width comes from the largest tolerance in the body,
      which the growth limit bounds;
    - the argument that a vertex has few neighbours to compare assumes equal
      radii. Taking vertices loosest first restores it. Ties keep storage
      order, so bodies with one tolerance get today's answer.
  - **Decision:** larger of the two. Rejected: the sum, which is what
    OpenCascade uses for interference
    ([its boolean specification](https://occt3d.com/dev/doc/overview/html/specification__boolean_operations.html)).
    With equal tolerances a sum would double today's threshold and change
    every existing answer.
  - **Decision:** refuse a non-transitive group. Rejected: merging it, which
    lets vertices join up in a chain.
  - **Oracle:** brute force over all triples in the test, with distances in
    exact integer arithmetic, as the stress tests did for one tolerance.
  - **Boundaries:** a pair exactly at, just under and just over the larger
    tolerance, in both argument orders; a value exactly at the growth limit
    and one step above; speed on a dense cluster with mixed values.
  - After an operation loosens a vertex, its neighbours must be checked again:
    a loose enough vertex can make a valid body invalid. P5-22 uses this rule
    as it is, with no second version of it.
  _Depends on: T1._

### S. Shared groundwork

- [x] **S0. The `kernel` crate, empty.**
  - Over `topology`, where bodies are built and checked as a whole. design.md's
    Crate layout gives its place.
  - A task of its own so that phases 4 and 5 can start in either order.
    Rejected: the first of P4-21 and P5-2 makes it, which leaves two tasks that
    might.
  - **Tests:** it builds on every CI target.
  _Depends on: nothing._

- [x] **P6-1. One change report for every operation.** _Decision._
  - The type design.md describes ("One change report"), in `kernel`. The drafts call
    it the account. Each entry for the result is one of:
    - **kept:** the operand's entity, with the same ID;
    - **moved:** the same, with new geometry;
    - **piece:** the entity it is part of. The only piece left is still a piece;
    - **merged:** every entity that went into it;
    - **made:** a role, and what it was made from: entities, and entries of the
      request by index.
  - A checker that takes the operands, the result and a report: every entity has
    one entry, every ID exists, and every operand entity has one fate.
  - Joining the reports of two steps into one.
  - **Decision:** one type, with the roles as each operation's own enum. Rejected:
    a type for each operation, which the feature tree would have to know one by one.
  - **Oracle:** reports written by hand for a box cut in two, and each broken in one
    way.
  - It keeps its phase 6 label, but comes before P4-21, the first operation to
    return one. Adding it later would reopen every operation.
  _Depends on: S0._

- [x] **S1. Invert a body.** _Decision._
  - Turn a solid inside out in one step: flip every face's sense and reverse
    every loop. Flipping the sense alone fails `validate()` with
    `WrongLoopWinding`.
  - Curves, surfaces and p-curves are untouched, and every entity keeps its
    ID. Each halfedge stays on its face with its p-curve; `next` and `prev`
    swap, and its origin becomes its twin's old origin. Free cycles reverse
    too. A marker moves to the halfedge that now starts at its corner; P4-18
    does that if this lands first.
  - Phase 5's subtract uses it. Import repair will use it for a whole shell.
  - **Decision:** whole body only. Rejected: reversing one face, which breaks
    pairing with its neighbours; and exchanging loops and p-curves between
    twins, which changes which ID is on which face.
  - A solid turned inside out passes `validate()`: no check today says which
    side is outside. The drafts plan one (S9).
  - **Oracle:** the signed volume of a box from the test's own triangles
    changes sign; inverting twice gives the same record, bit for bit.
  _Depends on: B2._

- [x] **S2. Bodies for tests.** _Decision._
  - An unpublished crate, as `shape-checks` is, that builds a box, a cylinder,
    a block with a hole, half a cylinder and, once B4 is in, a sheet, from sizes
    and a placement. G5, G6 and G7 add a frustum, a sphere and a torus.
  - Each builder also returns the facts a test compares with: counts, area and
    volume, in closed form.
  - It is for tests only. A test reads every `Cargo.toml` in the workspace and
    fails if this crate is anything but a dev-dependency.
  - **Decision:** a crate. Rejected: a feature of `topology`, which would be
    public and become a second modelling API; and leaving the copies in
    `examples/shared/`, which other crates already reach into by path.
  - **Oracle:** the box and cylinder equal the existing JSON fixtures.
  _Depends on: nothing. Adds a workspace member; no change to protected parts
  of the root `Cargo.toml`._

- [x] **S3. Geometric validity check.** _Decisions. Two PRs._
  `validate()` checks structure and winding. It never asks whether curves lie
  on their surfaces. Phases 4 and 5 and repair all need that answer.
  - **S3a: edges.** `Body::validate_geometry` runs `validate()`, then:
    - each p-curve has exactly its edge's parameter range, and stays in its
      surface's domain;
    - each vertex is at its edge's curve end, within the larger of the two
      tolerances;
    - the surface at the p-curve is within the edge's tolerance of the curve.
  - **S3b: loops.** Consecutive p-curves meet in `(u, v)`, at a distance that
    is under the tolerance once scaled by the surface's speed there. P4-19
    adds the marker, so write it with a place for one.
  - Distances are strict `<`, matching `coincident` and the import's gap rule.
  - Each fault names the entity, the distance, and where on the edge.
  - **Decision:** sampling. The distance is taken at a named number of points
    on each smooth piece, at equal parameters. It can miss a bump between
    samples, and the documentation says so. Rejected for now: closed-form
    cases only, which leaves out splines; and a proven bound, which needs a
    distance bound for every pair of shapes. The proven bound is the target;
    it belongs with phase 5's surface bounds.
  - **Not here:** whether a loop or body crosses itself. That waits for phase
    5's intersection code.
  - **Oracle:** bodies spoiled by a known distance: a vertex moved, a curve
    shifted, a p-curve shifted in `u` on a cylinder of known radius (distance
    `2r·sin(δ/2)`).
  - **Boundaries:** each at, just under and just over the tolerance, using
    powers of two so the distances are exact.
  _Depends on: T2. S3b after S3a._

- [x] **S7. Fit a p-curve at its edge's parameter.** _Decisions. Used by phase 4 and phase 5._
  - Given a curve, a surface (both as traits) and a tolerance: a `NurbsCurve2`
    `p` with `S(p(t))` near `C(t)` at the same `t`.
  - **It returns a bound on the 3D error, not the largest sampled error.**
    Between samples `h` apart, the distance is at most the sampled one plus
    `h²/8` times a bound on the second derivative of `S(p(t)) − C(t)`. That
    bound is closed form on analytic shapes, and comes from control points for
    splines. Samples are added until the bound meets the request, or a budget
    runs out: a typed error.
  - The caller may pass a function from `t` to `(u, v)`. P4-26a has one: the
    inverse angle map. Otherwise `(u, v)` comes from a closed form on an
    analytic surface (G4's formulas). A search over a whole spline surface needs
    phase 5's nearest-point code, so it is not part of this task.
  - The error meets the request with `<=`, as a fit does. S3 is strict, so a
    caller that stores the bound as the edge's tolerance stores the next `f64`
    above it. State this in both places.
  - **Where it sits.** In `fit`, right after task 32, and before P4-26a
    and P5-12. It doesn't need T or a body: it returns the error, and the
    caller stores it.
  - **Decision:** in `fit`. Rejected: in `topology`, which would then depend
    on the solver.
  - **Decision:** a bound. Rejected: the largest sampled error, which is an
    underestimate exactly when the fit is bad.
  - **Oracle:** an oblique ellipse on a cylinder, whose exact path is
    `v = v0 + A cos t`; its true error, checked densely in the test only, is
    never over the bound and within a stated factor of it.
  - **Boundaries:** a request just over, equal to and just under the bound of
    a given fit.
  _Depends on: 32._

### G. Ellipse, cone, sphere and torus

Rules for every shape in this track:
- Parameters follow the usual parametrisation of each shape, so nothing converts
  them (exact formulas: source to confirm).
- Each adds its variant to the `records` crate, with a JSON round trip.
- Each passes `shape-checks`, and has an oracle in its implicit equation,
  which shares nothing with the parametric form.
- `S_u × S_v` points away from the solid side (outward for a whole sphere,
  torus or cone), as `Cylinder` does.
- Each documents its seams: a full turn has its ends on one edge used twice.
- `GeometryError` is not non-exhaustive today, so a new variant is a breaking
  change. Flag it the first time.

- [x] **G3. `Ellipse` and `Ellipse2`.** _Decision._
  - Centre, two perpendicular axes and two radii; parameter is the angle, not
    arc length. Equal radii are allowed and stay an ellipse. Either axis may
    be the longer.
  - `Ellipse2` is the p-curve form: centre plus two non-parallel vectors, so
    it also covers an ellipse or circle seen through an affine map.
  - Full-turn and angle limits as `Circle` has them.
  - `winding()` in `validate.rs` gains the one-edge case, as `Circle2` has.
  - **Decision:** `Ellipse2` keeps the edge's angle as its parameter.
    Rejected: a rational spline, whose parameter isn't the angle, so it
    couldn't be paired with an exact `Ellipse`.
  - **Oracle:** the implicit equation; a plane cutting a cylinder at 45°, whose
    radii are `r` and `r√2`; perimeter bounds by inscribed polygons.
  - **Boundaries:** a radius at, just under and just over the extent limit;
    parallel vectors at the angular tolerance.
  _Depends on: 23a._

- [x] **G4. Closed-form p-curves in `geometry`.** _Decision._
  - One public function: given a curve and a surface, the exact p-curve at the
    edge's parameter, or "no closed form". With a rule
    for making seam ends agree.
  - Used by phase 4's caps, phase 5's intersections and S2.
  - Table of exact cases:

    | Curve on surface | P-curve |
    |---|---|
    | line, circle, ellipse on a plane | `Line2`, `Circle2`, `Ellipse2` |
    | ruling of a cylinder or cone | `Line2` |
    | circle of constant `v` on a cylinder, cone, sphere or torus | `Line2` |
    | meridian of a sphere or torus | `Line2`; on a sphere, split at the poles first |
    | ellipse cut obliquely from a cylinder or cone | none: a sinusoid. Fitted (S7) |
    | any other circle on a sphere or torus | none. Fitted (S7) |

  - **Decision:** in `geometry`. Rejected: writing it
    again for booleans.
  - **Oracle:** the surface at the p-curve equals the curve at many
    parameters, by each side's own evaluation.
  - Cases for G3 and G5-G7 are added as those shapes land.
  _Depends on: G3. Moves existing code: import tests and golden files must not
  change._

- [x] **G5. `Cone`.** _Decision._
  - Frame, radius at `v = 0`, and half-angle; `v` runs along the axis. One
    side of the apex only.
  - Half-angle strictly between 0 and 90°. One within the angular tolerance of
    0 is a cylinder and of 90° a plane: both refused by name. Exactly at the
    tolerance is accepted, since `is_parallel` is strict.
  - A `v` domain may end at the apex, where the normal is undefined by task
    21's rule: radius at `v` `<=` tolerance, with `L` the largest radius on
    the face.
  - **Decision (shared with task 27 and G6):** how `Surface::normal`, which
    takes no tolerance, applies that rule. Recommended: the constructor, which
    does take one, stores what is needed. Rejected: comparing with the exact
    apex or pole, since `cos(π/2)` isn't 0 in `f64`; and inventing a direction
    at the apex.
  - **Oracle:** implicit equation; the normal's angle to the axis is constant;
    lateral area of a frustum in closed form.
  - **Boundaries:** radius at `v` exactly at, under and over the tolerance.
  _Depends on: 23a._

- [x] **G6. `Sphere`.**
  - Frame and radius; `u` the longitude, `v` the latitude in `[−π/2, π/2]`.
  - Normal undefined where `R·cos v <=` tolerance, by task 21's rule.
  - **Oracle:** `|P − C| = R`; the normal is `(P − C)/R` away from the poles;
    area of a band between two latitudes.
  - **Boundaries:** `v` at each pole; just past it is refused; `R·cos v` at,
    under and over the tolerance.
  - A whole sphere as a body is one face with a seam and a collapsed side at
    each pole (`V=2, E=1, F=1`). It needs the marker (P4-18, P4-19).
  _Depends on: G5 (its decision)._

- [x] **G7. `Torus`.** _Decision._
  - Frame, major and minor radius, two angles. Both directions can have a
    seam: a whole torus is `V=1, E=2, F=1`, genus 1.
  - Where the domain reaches the inner part, the minor radius is below the major
    by more than the tolerance: at exactly the tolerance the inner circle is a
    point by task 21's rule, so `<=` is refused. This is the opposite of the usual
    extent rule; state it.
  - Where the `v` domain stays on the outer part, off the axis by more than the
    tolerance, the minor radius may equal or exceed the major. That part never
    touches itself. Rounding the end of a shaft by half its radius or more needs it.
  - **Decision:** limit the domain, and refuse by a typed error a torus that touches
    or crosses itself. Rejected: refusing every minor radius at or above the major,
    which refuses ordinary pins; and a spline there, which loses an exact surface.
  - **Oracle:** implicit equation; area `4π²Rr` by a sum in the test.
  - **Boundaries:** the two radii equal, and one step either side, each with a
    domain on the outer part and a whole one; a domain that just reaches the axis.
  _Depends on: G5 (its decision)._

- [x] **G8. Seam placement shared by all periodic surfaces.**
  - The code that shifts a face's loops by whole turns until they lie in one
    `u` range, handles
    any surface periodic in `u`, and the torus's second direction.
  - On a cylinder, a test checks that a hole is moved
    by a whole turn (PR #100). This task tests the same for the other surfaces.
  - **Oracle:** a patch across the seam, rotated by hand so that it isn't
    across the seam, gives the same model-space points.
  - **Boundaries:** a face of exactly a full turn, just under and just over.
  _Depends on: G4._

### X. STEP files

STEP support has been removed and is not on the current roadmap.

### For phase 5

Phase 4 doesn't wait for these. Phase 5 does.

- [x] **G1. Rigid transforms of shapes.** _Decision._
  - `RigidTransform` in `geometry`: rotation and translation, stored as a
    `Frame`. Composition and inverse.
  - A required method on `Curve` and `Surface` returns the moved shape, with
    the same parameters. P-curves never change.
  - Scaling and mirroring are not included: a mirror would make right-handed
    frames left-handed. A later task, not a non-goal.
  - **Decision:** a `Frame`. Rejected: a 4x4 matrix, which admits shears and
    drifts from a rotation.
  - **Decision:** a trait method. Rejected: matching on records, which fails
    for a shape with no record; and a wrapper shape, which hides the type that
    every "is it a plane" test looks for.
  - **Oracle:** `moved(S)(u,v)` equals the transform applied to `S(u,v)` with
    plain arithmetic in the test; a quarter turn with exact coordinates; a
    transform then its inverse returns the points within a stated error.
  _Depends on: 23a._

- [x] **G2. Transform a body.**
  - `Body::transform` moves every vertex, curve and surface. Same structure,
    IDs, kind, tolerances and p-curves. If a shape fails, the body is
    unchanged.
  - **Oracle:** every pairwise distance between vertices is unchanged within a
    stated error; `validate()` passes; a box moved by whole millimetres has
    exactly the expected coordinates.
  - **Boundary:** translation far enough that rounding reaches the linear
    tolerance is an error. State the limit; just under passes.
  _Depends on: G1, T1._

- [x] **M1. Volume and area.** _Decisions._
  - In `topology`, over the shape traits only, per face, shell and body. A
    sheet or an open shell has an area and no volume: a typed error.
  - Breaks in curves and surfaces split the integration. Seams and markers need
    no special case: the loop is followed as it is.
  - **Decision:** integrals on the exact shapes. Rejected: summing over a mesh,
    whose error is the mesh's, and which needs phase 7.
  - **Decision:** in `topology`, so that `validate_geometry` can use it.
    Rejected: `kernel`, which S9 couldn't reach.
  - **Oracle:** closed forms: box, cylinder, an obliquely cut cylinder
    (`πr²` times the length on its axis), and as they land frustum, sphere and
    torus (`2π²Rr²`). Random boxes cut from integer tetrahedra, with volumes in
    exact integers. Moving a body doesn't change it; inverting changes the sign.
  - **Boundary:** the caller's error just over, at and just under what a
    given number of points reaches; the returned error is never below the true
    one in any of these.
  - P5-9 stays separate and shares no code with this. The two check each other
    on every boolean result.
  _Depends on: B4, S2. Split volume and area if large._

- [x] **M1a. Test bodies close their loops in (u, v).** _Must fix (GP,
  2026-12-15): first after release 4._
  - The release-4 freeze found `area`, `shell_area` and `face_area` off from the
    nominal area by up to 3.7 times the returned error on rotated cylinders and
    half-cylinders about 1000 mm from the origin; none at 100 mm or nearer
    (issue #279).
  - The cause is in the test bodies, not in the measure. The builders gave a
    seam or an upright a p-curve of unit speed in `v` over the domain of its
    3D line, whose length is the distance between two placed vertices. Far from
    the origin that length differs from the nominal height by about
    ulp(|origin|), while the rims are at exactly `v = height`. The loop does
    not close in (u, v), and the body that was built has another area and
    volume than the nominal one. Measured against the body as built, the error
    held in every case.
  - The error's bound is not what was wrong: it gains no rounding term, and
    crates/topology/src/measure.rs does not change.
  - The fix: every straight edge of a test body has a 3D line whose domain is
    its nominal length, so each p-curve ends exactly where the next one starts.
  - **Oracle:** the freeze's far-origin sweep (random rotated cylinders and
    half-cylinders at 0, 1, 10, 100, 1000 and 10 000 mm) against the nominal
    area and volume: the returned error is never below how far off the value
    is. An inverted body has the same area. Each builder's loops close in
    (u, v) at every distance: exactly between straight p-curves, within
    rounding of a circle's sine and cosine at an arc.
  - What stays open is a kernel question, in enhancements.md: "The error of a
    measure does not cover p-curves that are off their edges".
  _Depends on: M1's area and volume (#249, #263)._

- [x] **M1b. A shell or body meets its whole target.** _Must fix (GP,
  2026-12-15): first after release 4._
  - Today each face gets an equal share of the target, and the shell or body
    fails with `ErrorNotReached` if one face misses its share, even when the
    summed error meets the whole target (enhancements.md, "A shell or body can
    miss its target with an error that meets it").
  - Return `Ok` when the summed error meets the whole target. Then a result
    whose error is `<=` the target is always returned, and an `ErrorNotReached`
    payload is always above it.
  - A behaviour change: calls that failed may succeed. Say so in the changelog
    and usage.md.
  - **Oracle:** the freeze's tetrahedron at 3e-9 mm³; bodies whose faces
    converge at very different rates.
  - **Boundary:** a summed error exactly at, just under and just over the target.
  _Depends on: M1's area and volume (#249, #263)._

- [x] **S8. Winding of every loop.** _Decisions. Two PRs._
  Checked in the code: `winding()` in `validate.rs` judges loops of `Line2`,
  and a single `Circle2`. It returns "can't judge" for anything else, and the
  body passes. Phase 4's caps have spline p-curves, and most faces a boolean
  makes mix lines and arcs.
  - [x] **S8a: lines, arcs and ellipses.** Signed area in `(u, v)`, closed form for
    each piece, with a bound on rounding. An area `<=` its bound is a fault:
    too thin to judge.
  - [x] **S8b: splines.** The same by quadrature on each Bézier piece: exact up to
    rounding for polynomial pieces with enough points. Rational pieces carry a
    bound from their derivatives.
  - Straight-sided loops keep today's exact rule.
  - **Markers are followed, not skipped.** The path along a collapsed side is
    one more piece of the loop, of any type. Without it a sphere's loop encloses
    no area, and a cone's has a gap. P4-19 does this for straight paths;
    whichever lands second makes the two agree.
  - **Decision:** area with a bound. Rejected: replacing arcs by chords, which
    can give the wrong sign for a slot; and PR #72's suggestion of the lowest
    point on the arcs, which needs the sign of a tangent where two smooth
    pieces join.
  - Existing bodies may begin to fail: flag it and log it in test-changes.md.
  - **Oracle:** slot, half disc, lens, crescent and rounded rectangle, by
    hand; each reversed; each arc written as a rational spline gives the same
    sign. Areas just above and just below the bound.
  _Depends on: G3. S8b on 28 as well._

- [x] **S9. A solid is the right way out.** _Decision._
  - Checked in the code: nothing looks at this today. A box with every face
    reversed passes `validate()`.
  - **Shell by shell.** Each outer shell has a positive volume and each void a
    negative one. The body's total says nothing: a block with a cavity turned
    the wrong way still has a positive total.
  - The volume comes from M1's face integral, with its error. A volume `<=` its
    error is reported as undecided, not as valid.
  - Part of `validate_geometry`, not of `validate()`, since it evaluates
    shapes. Sheets are not judged.
  - **The signed volume of each shell is also returned by a function of its
    own.** Phase 5 (P5-30) calls that first, so that it can report a negative
    shell in its own result as a cavity, where this check reports a fault.
  - Before V1, every shell counts as an outer one, as in phase 5's first
    version.
  - **Decision:** volume. Rejected: a ray from outside (P5-30's plan), which
    needs phase 5's intersections and can hit an edge. P5-30 uses this one, and
    may keep the ray as a second opinion in tests.
  - It doesn't show that shells are apart, or that a void is inside its outer
    shell. P5-47 does.
  - **Oracle:** S2's bodies and their inverses (S1); a box in a box with the
    inner one both ways.
  - **Boundary:** a plate thin enough that its volume is just above, then just
    below, the error.
  _Depends on: M1, S1, S3._

### K. `.brep` files, for tests only

A second opinion on rcad's volume, area and validity. The public repository
`oakprow-labs/gangplank` runs OCCT (Open CASCADE) on simple shapes of our own and
writes each as a text `.brep` file. The crate `test-brep` reads the files and builds
rcad bodies from them, and tests compare rcad's numbers with OCCT's. design.md's
Testing strategy has the rules for using OCCT here. The labels are new; this track has
no draft.

- **Tests only.** `test-brep` sits beside `test-bodies`, is never published and has no
  outside dependency. rcad's public API does not change. `.brep` stays outside what
  rcad offers its users (design.md's Non-goals).
- **Nothing waits for this track.** Phases 4 and 5 can be done without it.
- **Stored in the repository:** each file, OCCT's numbers for it, gangplank's commit
  and OCCT's version.
- **A formula comes first** wherever a shape has one, and OCCT's number second. A
  difference over the limit is looked into, and its cause written down, before the
  limit or any code is changed.
- **The limit.** A difference from OCCT's number passes when it is `<=` rcad's own
  returned error plus an allowance for the tolerances stored in the file. K6 fixes the
  allowance, when OCCT's own error has been measured.
- **Refusals.** What a task doesn't cover yet is a typed error that names it, never a
  wrong body. Spheres wait for G6; a task for them is added here once it is done.

- [ ] **K1. The crate, with a file's header and positions.**
  - `test-brep`, over `topology` and the crates below it. It takes the text of a file
    and returns its header and the positions its shapes are placed at.
  - The same PR adds the crate to the crate lists of `ci.yml` and `nightly.yml`, and
    to the crate tables of README.md and usage.md. The two workflow files are
    protected: the PR adds only these entries to them, and waits for the owner.
  - The test that keeps `test-bodies` a dev-dependency (S2) covers this crate too.
  - **Oracle:** positions worked out by hand. A stored file without gangplank's commit
    and OCCT's version beside it fails a test.
  - **Boundary:** a file cut off at the end of what is read, and one character before.
    A position that is off a rigid motion (G1) by just under, at and just over the
    limit the task sets for it, with `<` or `<=` stated.
  _Depends on: S2, G1._

- [ ] **K2. Curves.**
  - Lines, circles, ellipses and splines, in space and in a surface's `(u, v)`, as
    rcad's own curves. A kind that rcad doesn't have is a typed error that names it.
  - **Oracle:** ends, inner points and direction worked out by hand from the file's
    numbers; every curve passes `shape-checks`.
  - **Boundary:** a size of each kind just under, at and just over the limit of rcad's
    constructor, whose own error comes back; a spline of rcad's highest degree, and of
    one more.
  _Depends on: K1, G3, 25. Split off the curves in `(u, v)` if large._

- [ ] **K3. Surfaces.**
  - Planes, cylinders, cones, tori and splines, as rcad's own surfaces. A sphere is a
    typed error until G6 is done.
  - **Oracle:** each shape's implicit equation; for a spline, points worked out by
    hand; the side the normal is on, by hand; every surface passes `shape-checks`.
  - **Boundary:** as in K2, for each kind.
  _Depends on: K1, G5, G7, 27._

- [ ] **K4. The shape tree, parsed only.**
  - What a file says about its solids, shells, faces, loops, edges and vertices, and
    how they refer to one another and to what K1 to K3 read, in the crate's own types.
    No rcad body is made yet.
  - **Oracle:** counts by hand for a block (8, 12, 6), a cylinder and a plate with a
    round hole; each edge of a closed solid is used twice, once each way.
  - **Boundary:** a reference to the last entity there is, and to one past it. A shape
    that contains itself is a typed error, not an endless loop.
  _Depends on: K2, K3._

- [ ] **K5. Flat faces with round holes.**
  - The first rcad bodies: one flat face as a sheet (B4), with an outline of lines and
    arcs, and round holes.
  - **Oracle:** the area (M1) by formula, the outline's less the holes', within rcad's
    returned error for sizes in whole millimetres; counts and free edges by hand;
    `validate()` and the geometric check (S3).
  - **Boundary:** no hole, one and two; a hole of the smallest radius that `Circle`
    takes, one step over and one step under.
  _Depends on: K4, B4, G4, S3 (the area measure is in: #249)._

- [ ] **K6. Flat-sided bodies and the first comparison with OCCT.** _Decision._
  - Solids with flat faces only: a block, a wedge, and a block with a square hole
    through it, each upright, and turned and moved.
  - Each passes every check, `validate()` and the geometric one, before its numbers are
    compared. Then its volume, area and validity are compared with OCCT's.
  - OCCT's own error is measured first, on every kind of shape in K6 to K9 that has a
    formula, the curved ones too. That needs only OCCT's stored numbers.
  - **Decision:** the size of the allowance, from that measurement. Rejected: a round
    number chosen beforehand, which could hide a small fault or fail a good body.
  - **Oracle:** volume and area by formula, counts and genus by hand; then OCCT's
    numbers.
  - **Boundary:** a difference just under, at and just over the limit; a stored
    tolerance one step under T2's growth limit and at it, which pass, and one step
    above, which doesn't.
  _Depends on: K5, T2 (the volume measure is in: #263). Split off the measurement of
  OCCT's error if large._

- [ ] **K7. Cylinders and tori.**
  - Solids with `Cylinder` and `Torus` faces, seams included: a cylinder, half a
    cylinder, a plate with a round hole, and a whole torus.
  - **Oracle:** formulas, among them `πr²h`, `2π²Rr²` and `4π²Rr`; counts and genus by
    hand (`V=1, E=2, F=1` for the torus); then OCCT's numbers.
  - **Boundary:** a full turn, just under one, and just over one, which is refused; a
    torus whose two radii differ by the linear tolerance, which is refused, and by one
    step more (G7).
  _Depends on: K6, G7, G8._

- [ ] **K8. Cones.**
  - Solids with `Cone` faces: a frustum, and a cone up to its apex, with P4-18's
    marker there.
  - **Oracle:** volume and area by formula; counts by hand (`V=2, E=2, F=2` for the
    whole cone); then OCCT's numbers.
  - **Boundary:** a frustum whose smaller radius is just under, at and just over the
    linear tolerance (G5, P4-19).
  _Depends on: K7, G5, P4-19._

- [ ] **K9. Spline faces.**
  - Solids with spline faces and edges, with and without weights. Few of them have a
    formula, so OCCT's numbers matter most here.
  - **Oracle:** by formula, a spline profile pushed straight, and a cylinder written as
    splines against K7's; then OCCT's numbers, for bodies without a formula too.
  - **Boundary:** an inner knot repeated as often as the degree, which is a crease, once
    less, and once more, which is refused.
  _Depends on: K7, 27, 28._

---

## Phase 4 — construction operations, first version

Builds surfaces and bodies from curves: extrude, revolve, ruled, loft and sweep.
design.md's NURBS section has the choices ("Choices for phase 4"). The reasons, the
comparison with other kernels, what is refused and what comes later (`P4-L*`) are in
[drafts/phase-4.md](drafts/phase-4.md). Where it differs from this file, this file
holds.

- **Can start** once the tasks each one names are done. The shortest way to
  something useful is extruded solids: P4-1, 2 and 5, then 7, 9, 21 and 22.
- **Task 31 must accept rows of weighted 4D points,** or P4-13 is blocked. Settle
  it when task 31 is written.
- **Recheck the sizes** when phase 3 is done. A task marked "size uncertain" leans
  on code that doesn't exist yet, and may be split.
- **Breaker passes** follow P4-18 to P4-20, the first extruded and revolved bodies,
  the lofts, and the sweeps.
- **The phase is done** when P4-32 is: every operation's result is saved
  and loaded back.

### `nurbs`

- [x] **P4-1. Conics and lines as splines, with their p-curves.** _Decision._
  - `Line` and `Circle`, with any domain up to a full turn, as `NurbsCurve`.
    `Ellipse` joins when G3 has it.
  - The p-curve is made in the same call, from the same knots and weights: on a
    plane, the curve's control points in the plane's axes.
  - Arcs of at most a quarter turn (`<=`), with weights `cos(half-angle)`. The
    knots are the angles where arcs join, so the domain is the circle's own.
  - The angle map `psi` and its inverse, as public functions. P4-26a needs them.
  - **Decision:** the parameter is the spline's. Rejected: keeping the angle,
    which no rational curve can do; and converting one curve of an edge alone.
  - **Oracles:** `|p - centre| = R`, and `p` in the circle's plane; the point
    at `t` equals the analytic point at `psi(t)`; the curve and the p-curve
    through the plane agree at equal `t`.
  - **Boundaries:** a domain of exactly `pi/2` gives one arc, one ulp more
    gives two; a full turn gives four.
  _Depends on: 23a, 25._

- [x] **P4-2. Reverse, join, and move the start.**
  - Reverse a curve or p-curve on the same domain: `C_rev(t) = C(a + b - t)`,
    with the end knots copied, not computed.
  - Join two curves end to start, scaling the second's weights to match.
  - Move the start of a closed curve. Refused at a crease, which would then be
    inside the curve.
  - Surfaces are not reversed. A face's `same_sense` already says which way its
    normal points.
  - **Oracles:** the identity above, at mirrored parameters; joined pieces equal
    the originals at mapped parameters; twice reversed is the original.
  - **Boundaries:** a gap just under the linear tolerance joins, exactly at it
    is refused (`<`, as coincidence is). Knots one ulp apart that meet after
    reversal are an error, not a wrong multiplicity.
  _Depends on: 26._

- [x] **P4-3. Knot removal.** _Decision._
  - Remove a knot up to a given number of times while the change stays within a
    bound. Return how many times it came out, and the bound.
  - **Decision:** how the bound is computed, and for weighted curves, how an
    error on weighted points becomes a distance. Record the rejected one.
  - **Oracles:** a knot just inserted (26) comes out again; the true change,
    measured densely in the test, is within the returned bound.
  - **Boundaries:** a bound just under, at and just over the caller's limit
    (`<=` succeeds).
  _Size uncertain: the weighted case may be its own task._ _Depends on: 26._

- [x] **P4-4. Degree elevation.** _Decision._
  - Split into Bézier pieces, raise each, then take the added knots out again.
    Each interior knot's multiplicity rises by exactly one.
  - **Decision:** this route. Rejected: a direct formula on the whole curve,
    which is harder to review and gains only speed.
  - **Oracles:** the shape is unchanged at equal parameters; the knots are as
    stated; a polynomial of known degree.
  - **Boundaries:** 24 to 25 succeeds; 25 to 26 is an error.
  _Depends on: 26, P4-3._

- [x] **P4-5. Creases.** _Decision._
  - Find the breaks of a curve where the two one-sided tangents meet at or above
    the crease angle, and split there. For a surface, the same for its `u` and
    `v` breaks.
  - The angle comes from `atan2` of the cross and dot products, which stays
    accurate near 0 and near 180 degrees.
  - **Decision:** an angle strictly under the crease angle is smooth (`<`).
    Rejected: `Tolerance::is_parallel`,
    which treats a full reversal as parallel.
  - **Limit to record:** only listed breaks are tested. A cusp inside one
    polynomial piece is not found.
  - **Oracles:** polylines with corners of known angle; a circle from P4-1 has
    breaks but no creases.
  - **Boundaries:** just under the angle is smooth; at and just over it is a
    crease; 180 degrees is a crease.
  - Import repair will also use this.
  _Depends on: 26, 27, 28 for the surface part._

- [x] **P4-6. Position and tangent match across a boundary.**
  - The largest gap, and the largest angle between normals, along a shared
    boundary of two surfaces, or the seam of one. It sits beside task 29's
    curvature measure and samples the same way.
  - Where a normal is undefined by task 21's rule, the sample is left out and
    counted in the result.
  - **Oracles:** two halves of a sphere; a plane tangent to a cylinder, then
    tilted by a known angle; two patches moved apart by a known gap.
  _Depends on: 29._

### `construct`

- [x] **P4-7. The crate, and extruded surfaces.** _Decision._
  - New crate over `numeric`, `geometry`, `nurbs` and `fit`. It never sees
    `topology`.
  - A `Line` gives a `Plane`. A `Circle` whose axis is parallel to the direction
    gives a `Cylinder` with the circle's own frame and domain. Anything else,
    including a circle pushed at an angle, gives a spline surface, linear in
    `v`, with `v` the distance.
  - **Decision:** the kind is chosen from the curve's *type*. Rejected: looking
    for lines and circles among spline input, which is recognition within a
    tolerance.
  - **Oracles:** every point is a profile point plus `v` times the direction;
    the cylinder's points are at the radius; a tilted circle gives points on the
    known elliptic cylinder, as a point set.
  - **Boundaries:** axis and direction just under the angular tolerance apart
    give a `Cylinder`, at it and just over a spline (`<`); a length at the linear
    tolerance is refused or accepted as `Plane::new` does it. Along the curve's
    own plane is an error.
  _Depends on: 23a, 27, P4-1._

- [x] **P4-8. Surfaces of revolution.** _Decision._
  - For a curve in a plane through the axis, up to a full turn. A line parallel
    to the axis gives a `Cylinder`, a perpendicular one a `Plane`, anything else
    an exact rational surface. Spline parameters round the axis are P4-1's.
  - The `Plane` is widened past the swept area by the linear tolerance, as
    import does, so that p-curves on its rim stay in its domain.
  - The result says which sides collapse onto the axis.
  - **Decision:** the parameter round the axis. Rejected: the angle,
    which no rational surface can follow.
  - **Oracles:** radius and height of each point against the profile's, as point
    sets or through `psi`; a half circle gives `|p - centre| = R`; a slanted line
    satisfies the cone's equation.
  - **Boundaries:** angle of a full turn accepted, one ulp more refused; a line
    at the angular tolerance from parallel; a curve wholly on the axis is an
    error; a curve that crosses the axis is an error.
  _Depends on: 27, P4-1, P4-7._

- [x] **P4-9. Planar profiles.** _Decision._
  - A type for one outer loop and any number of holes, each a closed ring of
    curves in one plane. It finds the plane, splits at creases (P4-5), joins the
    ends, turns loops the right way round, and gives each curve's p-curve on the
    plane.
  - For a spline that p-curve is its control points in the plane's axes, with
    the same weights and knots. The distance between the two is then just the
    distance out of the plane.
  - Orientation is the sign of the enclosed area. An area too small to have a
    sign, relative to the perimeter times the tolerance, is an error.
  - **Decision:** how far out of plane a curve may be: strictly within a tenth of
    the linear tolerance, as a named constant. Rejected:
    the whole linear tolerance, which leaves nothing for later steps.
  - Whether a hole lies inside the outer loop is not checked, for the same
    reason as self-crossing.
  - **Oracles:** areas of a rectangle, circle and ellipse in closed form; the
    p-curve through the plane equals the curve at equal parameters.
  - **Boundaries:** just under, at and just over the planarity limit (`<`);
    clockwise input is reversed.
  _Depends on: P4-1, P4-2, P4-5, P4-7._

- [x] **P4-10. Compatible sections, and ruled surfaces.** _Decision._
  - Give several curves one domain, one degree (P4-4) and one knot vector. The
    parameters change, so the *stored* edge curves are the changed ones and
    their p-curves follow them. No existing body is touched.
  - Scale each segment's end weights to 1; refuse it if they differ.
  - A ruled surface is then linear between two such curves.
  - **Decision:** knots closer than a relative limit count as one. Rejected:
    exact comparison, which leaves knots an ulp apart and the fit nearly
    singular. Record the limit and how it was measured.
  - **Oracles:** each curve keeps its shape, through the known map of
    parameters; the ruled surface between two lines, in closed form; between two
    circles, a cone or cylinder as a point set.
  - **Boundaries:** knots just under, at and just over the limit; the changed
    knots stay within `MAX_KNOT`; an open section with a closed one is an error.
  _Depends on: 27, P4-4, P4-7._

- [x] **P4-11. Lining up sections.** _Decision._
  - Check that all sections have the same number of segments. Turn them the same
    way round. For closed sections, choose the start that gives the least twist:
    among the segment starts, or along the curve when the section is one smooth
    closed segment.
  - An option to use the sections exactly as given (off by default).
  - The result says what was turned and moved, so that the caller can see it.
  - **Decision:** the twist measure and the rule for ties. Rejected: any
    tie-break that depends on rounding.
  - **Oracles:** a section rotated by a known amount comes back; a mirrored one
    is turned; a square turned by 45 degrees has two equal answers and always
    gives the same one.
  - **Boundaries:** counts of `n` and `n + 1` give the named error.
  _Depends on: P4-2, P4-9 for orientation, P4-10._

- [x] **P4-12. Splitting sections at matching points.** _Decision._
  - The caller gives, for each section, the same number of points in order, each
    a segment and a parameter. The helper cuts every section there, so that the
    counts are equal.
  - A joint the caller did not list is joined up if it is smooth. If it is a
    crease the helper returns an error naming it. So a rounded rectangle can be
    cut at the middles of its arcs to match a square.
  - The list of points is a plain public type. P4-L1 returns the same one.
  - **Decision:** points are parameters, not positions. Rejected: positions in
    space, which need a search and a tolerance.
  - **Oracles:** every output point is the original curve's point at the mapped
    parameter; a circle cut at four equal angles gives four equal arcs; lofting
    a section cut at its own corners gives the same surface as without the
    helper.
  - **Boundaries:** a point on an existing joint adds no piece; a piece with its
    length just under or at the linear tolerance is an error; points out of
    order are an error.
  _Depends on: P4-2, P4-5, P4-11._

- [x] **P4-13. Lofted surfaces.** _Decision._
  - Interpolate compatible sections across `v`, in weighted coordinates, with
    the degree `min(3, sections - 1)` unless the caller chooses. Every section
    is a curve of the result, to rounding. The first and last rows of control
    points are the end sections, copied.
  - The parameters and knots across sections are computed once for all segments
    (so that neighbouring faces agree along their shared edge), using `fit`'s `Parameterization`, which defaults to centripetal.
  - A weight at or below zero in the result is an error.
  - **Decision:** weighted coordinates. Rejected: interpolating positions and
    weights separately, which does not reproduce circles.
  - **Oracles:** sections cut from a known surface give it back; each section is
    met within 1e-12 of the model's size; circles of equal weights keep constant
    weights; neighbouring segments share their boundary bit for bit.
  - **Boundaries:** two, three and four sections (degree 1, 2, 3); weights that
    interpolate to just above and just below zero; two neighbouring sections
    under the linear tolerance apart are an error.
  _Size uncertain: depends on 31._ _Depends on: 31, P4-10._

- [x] **P4-14. Sharp sections, and ends at a point.**
  - A sharp flag on an inner section makes two lofts that share that section.
    On the first or last section the flag is an error, not ignored.
  - The first or last section may be a point. It becomes a row of equal control
    points with its neighbour's weights, and the result says that side
    collapses.
  - **Oracles:** sections on a polyline with sharp flags give the ruled surface
    between each pair; a circle and a point give a cone's equation; without the
    flag, the surface is smooth at that section (P4-6).
  - **Boundaries:** a flag on the second and second-last of three and four
    sections; a point as an inner section is an error.
  _Depends on: P4-6, P4-13._

- [x] **P4-15. Tangent and curvature at a loft's ends.**
  - Prescribe the first and second `v` derivatives at the first and last
    section, through task 31's end constraints with the weight's derivatives set
    to zero. A helper takes them from a neighbouring surface.
  - **Oracles:** the derivatives at the ends are the ones given; a loft beside a
    sphere or cylinder has position, tangent and curvature mismatches measured
    by P4-6 and 29, which share no code with it.
  - **Boundaries:** a tangent of zero length is an error; the fewest sections
    each constraint allows, and one fewer.
  - The measured bounds go to the owner before design.md states one.
  _Depends on: 29, 31, P4-6, P4-13._

- [x] **P4-16. Frames along a path.** _Decision._
  - Rotation-minimising by double reflection (Wang, Jüttler, Zheng and Liu,
    2008), fixed direction, and Frenet.
  - The samples are fixed by the path alone: per smooth piece, by a stated rule.
    The frame between two samples is one step from the one before. So asking for
    more sections never changes a frame already given, and a sweep repeats bit
    for bit.
  - **Decision:** the sampling rule, with the error measured against a path of
    known twist. Rejected: sampling that follows the sweep's refinement, which
    would move earlier sections.
  - **Oracles:** on a plane path the frame turns with the tangent and no more;
    on a helix its turn against Frenet is the integral of torsion, in closed
    form; halving the step divides the error by about 16.
  - **Boundaries:** Frenet at an inflection and on a straight line is a named
    error; a crease in the path is an error; a fixed direction parallel to the
    tangent is an error.
  _Depends on: 25, P4-5, P4-7._

- [x] **P4-17. Swept surfaces to a tolerance.** _Decision._
  - Place the profile by the frames at some parameters, loft through them
    (P4-13), compare with the exact placement between them, and add sections
    where it is worst. Stop at the tolerance, at a budget, or when it stalls.
    Only the first is a success.
  - `FitTolerance` is always given: it has no default (PR #87), and none is
    added. The end sections are exact.
  - A path that bends more tightly than the profile's extent on that side is
    refused, because the surface would fold.
  - **Decision:** what the error claim covers. It is measured at stated samples
    against the placement by P4-16's frames, not proved between them. Rejected:
    claiming a bound that nothing supports.
  - **Oracles:** a circular path gives P4-8's revolution, as a point set, within
    the tolerance; a straight path gives P4-7's surface; tests sample far more
    densely than the code does.
  - **Boundaries:** error just under, at and just over the tolerance (`<=`
    passes, as a fit does); the last section the budget allows, and one more; a
    bend just above and just below the profile's extent.
  _Size uncertain: the loop. Split the fold check out if needed._
  _Depends on: 32 for its stopping rules, P4-13, P4-16. Tests: P4-7, P4-8._

### `topology`

- [x] **P4-18. The collapsed-side marker.** _Decisions._
  - An optional field on `HalfEdge`: the loop's path in `(u, v)` along the
    collapsed side just before that halfedge starts. It is a p-curve and a flag
    for which way the loop runs along it. `Corner::Before` already names the
    place; it stores nothing itself. Tessellation will follow this path at a pole,
    so its documentation must say which end is first.
  - A setter and a remover on `Body`, like `set_face_sense`. A body without
    markers is unchanged.
  - An Euler operator that would attach at, remove, or move to another surface a
    marked corner is refused with a typed error. The caller takes the marker off
    first.
  - Inverting a body moves each marker to the halfedge that now starts at its
    corner, and flips the flag.
  - **Decisions:** data on a halfedge, not an entity, so no stable ID and no
    change to the counts. Rejected: an entity;
    and the two flagged edges that design.md rejects. Also: refusing at a marked corner.
    Rejected: choosing a side to keep it on, which needs geometry.
  - **Oracles:** the counts by hand: a cone has `V=2, E=2, F=2` and a sphere
    `V=2, E=1, F=1`, and both give 0; each operator at a marked corner leaves the
    body as it was; inverting twice gives the original.
  - Changes the public API of `topology`: flag it.
  _Depends on: B1, B2, B3 (free halfedges, and the operators that know them),
  S1 (invert a body)._

- [x] **P4-19. Markers in the checks and records.** _Decision._
  - The winding check follows the marker: its start in `(u, v)` is one more
    corner of the polygon, and its p-curve must be a `Line2`, like the rest, for
    the loop to be judged.
  - The vertex-fan, edge, loop and Euler checks pass it by and are not changed.
    Tests show why that is right: at a cone's apex one halfedge starts, and
    the fan has one step.
  - The geometric check confirms that the path starts and ends where its
    neighbours do, and that the surface stays within the vertex's tolerance of
    the vertex all along it.
  - A record field, left out when there is no marker, as `same_sense` is. Existing
    JSON keeps its bytes.
  - **Decision:** what counts as collapsed: all of it strictly within the
    vertex's tolerance. Rejected: any short
    side, which hides real edges.
  - **Oracles:** hand-built cone and sphere pass; the sphere without its markers
    is `DegenerateLoop`; each is `WrongLoopWinding` when its sense is flipped
    alone; the fan and Euler checks pass on both with no change to their code; a
    round trip gives the same body.
  - **Boundaries:** a surface point just under, at and just over the tolerance
    from the vertex (`<`); a path end one step away from its neighbour's.
  _Depends on: S3 (geometric validity check), T1, T2 (vertex tolerance and
  checking with mixed tolerances), P4-18._

- [x] **P4-20. A hole through a solid: the genus operator.** _Decision._
  - Mäntylä's operator that removes a face and makes its loop a hole in another
    face of the same shell, which adds a handle, and its inverse. Given p-curves
    for the loop on its new surface, as `make_edge_face` is.
  - The removed face must have one loop. Two shells, where the operator would
    join them instead, is an error.
  - **Decision:** the same shell only. Rejected: also joining shells, which no
    task needs.
  - **Oracles:** the counts by hand: a closed edge, this operator, then
    `make_edge_kill_hole` give a torus with `V=1, E=2, F=1`; the operator and its
    inverse give back the body; the seeded random sequences in the operator tests
    gain it.
  _Depends on: B3 (remove a face, leaving free halfedges)._

### `kernel`

- [x] **P4-21. The crate, and a builder for layered bodies.** _Decision._
  - In `kernel`, which S0 creates, over `topology`, `construct` and what they
    use.
  - One routine makes every extruded, lofted and swept body: rings of `n` edges,
    stacked in layers, with side faces between them and a cap at each end, all
    through Euler operators. The geometry is given to it. Without caps it makes a
    sheet with free edges.
  - It returns the body and its change report (P6-1): the cap at each end, the
    side face and edges for each segment and layer, and the edge and vertices at
    each profile point. P6-1's checker runs on every body these tests build.
  - A ring of one closed edge gives a seam.
  - **Decision:** one routine. Rejected: one per operation, which repeats the
    part that is easiest to get wrong.
  - **Oracles:** counts for `n` segments and `m` layers, by formula; a box and a
    cylinder have the counts of tasks 12 and 13 (8, 12, 6 and 2, 3, 3);
    `validate()`; the geometric check; a sheet has exactly the expected free
    halfedges.
  - **Boundaries:** one, two and three segments; one and two layers.
  _Size uncertain._ _Depends on: S0 (the crate), 28, B4 (body kind), T1, T2 (tolerance), S1
  (invert a body), S2 (test builders), S3 (geometric validity check), P6-1 (the change
  report)._

- [x] **P4-22. Extruded bodies.**
  - A profile without holes and a vector, as a solid or a sheet. Direction may
    be at an angle to the plane. `same_sense` is set so that normals point out.
  - **Oracles:** a rectangle gives six `Plane` faces and the box of task 12; a
    circle the cylinder of task 13; the volume, integrated in the test, is the
    area times the height, for a spline profile too.
  - **Boundaries:** a height at the linear tolerance; both signs of the
    direction; a direction in the plane is an error.
  _Depends on: P4-7, P4-9, P4-21._

- [x] **P4-23. Profiles with holes.**
  - Each hole becomes a tunnel through P4-20. It is written in the layered
    builder, so that sweeps get it too.
  - **Oracles:** a plate with `k` holes has genus `k` from its counts; the
    volume; the walls of a round hole are `Cylinder` faces with `same_sense`
    false.
  - **Boundaries:** one and two holes.
  _Depends on: P4-20, P4-22._

- [x] **P4-24. Revolved bodies: part turns, and solids on the axis.**
  - Profiles whose plane holds the axis, and whose sides come out as `Plane` and
    `Cylinder`. Other sides are a named error until P4-26 and 27. A part turn
    has two planar caps. On a full turn, an edge along the axis disappears; on a
    part turn it is an edge shared by the caps.
  - A flat end that reaches the axis is a `Plane` disc with one edge: no seam and
    no marker.
  - **Oracles:** a rectangle with a side on the axis gives task 13's cylinder;
    the volume by Pappus's theorem; `validate()` and the geometric check.
  - **Boundaries:** a full turn, one ulp less, and one more; an edge just under,
    at and just over the linear tolerance from the axis; a profile that meets the
    axis at one point: refused on a full turn.
  _Size uncertain._ _Depends on: P4-8, P4-9, P4-21._

- [x] **P4-25. Rings.**
  - A full turn of a profile clear of the axis, which has genus 1.
  - **Oracles:** a washer has two `Plane` and two `Cylinder` faces, with
    `V=4, E=6, F=4, L=6`; a spline profile of one closed segment gives
    `V=1, E=2, F=1`; volume by Pappus.
  _Depends on: P4-20, P4-24._

- [x] **P4-26. Revolved bodies with spline sides, and poles.**
  - Sides of spline type, next to one another or to a `Plane`. The circles
    between them are spline edges, so every p-curve is exact and nothing is
    fitted.
  - Poles, where a spline side meets the axis, with markers.
  - A spline side next to a surface that uses the angle is a named error until
    P4-26a.
  - **Oracles:** a half circle given as a spline makes a sphere with
    `V=2, E=1, F=1`, two markers and `|p - centre| = R`; a spline dome on a flat
    base passes `validate()` and the geometric check.
  - **Boundaries:** a profile end just under and at the linear tolerance from the
    axis.
  _Depends on: P4-19, P4-24._

- [x] **P4-26a. A spline side next to a cylinder.** _Decision._
  - The shared edge stays an exact `Circle`, with the angle as its parameter. The
    p-curve on the spline side is fitted to P4-1's inverse angle map, which is
    smooth and known, so no search is needed. The fit aims far inside the linear
    tolerance, and the error is held as the edge's tolerance when it is not.
  - The same holds for a spline side next to a `Cone`, `Sphere` or `Torus`.
  - **Decision:** keep the analytic circle and fit the spline side. Rejected:
    making the whole revolution splines, which gives up exact cylinders.
  - **Oracles:** a cylinder with a domed spline end passes the geometric check at
    the default tolerance; the fitted path, through the surface, against the
    circle at equal angles, sampled far more densely than the fit.
  - **Boundaries:** a fit just under, at and just over the bound it was given
    (`<=`, as a fit); part turns and full turns.
  _Depends on: S7 (p-curve fitted at its edge's parameter), T1, T2
  (edge tolerance), P4-26._

- [x] **P4-27. Cones, spheres and tori from revolution.**
  - A slanted line gives a `Cone`, an arc centred on the axis a `Sphere`, another
    arc in the axis plane a `Torus`. These replace the splines P4-8 gave.
  - **Oracles:** each surface's own equation; counts equal P4-26's for the same
    profile; P4-8's spline surface as a point set.
  - **Boundaries:** an arc centre just under, at and just over the linear
    tolerance from the axis; tube and ring radii equal, where an arc on the outer
    part gives a torus and one that reaches the inner part is an error.
  - May be two tasks: `Cone`, then `Sphere` and `Torus`.
  _Depends on: G5, G6, G7 (cone, sphere, torus), P4-19, P4-25, P4-26._

- [x] **P4-28. Lofted and ruled bodies.**
  - Sections to side faces, one per segment, plus planar caps from P4-9 or none.
    A ruled loft through more than two sections has one layer per pair, since
    each join is a crease.
  - An edge shared by two side faces is taken from one of them, and the check
    confirms the other.
  - **Oracles:** a loft between equal squares is a box in shape; between squares
    of two sizes, a frustum's volume; three circles give one side face with a
    seam; `validate()` and the geometric check.
  - **Boundaries:** an end section just under, at and just over the planarity
    limit: refused for a solid and accepted for a sheet.
  _Depends on: P4-9, P4-10, P4-11, P4-13, P4-21._

- [x] **P4-29. Lofted bodies with sharp sections and point ends.**
  - A sharp section is an extra layer. A point end has one vertex, no cap, and a
    marker on each side face.
  - **Oracles:** a square and a point give a pyramid's counts and volume; a
    circle and a point the cone's `V=2, E=2, F=2`; with one sharp section the face
    count doubles.
  - **Boundaries:** points at both ends, with one section and with two between.
  _Depends on: P4-14, P4-19, P4-28._

- [x] **P4-30. Swept bodies.**
  - A profile with any holes along an open smooth path, as a solid or sheet. The
    profile is given in place, at the path's start, or relative to its frame.
  - The edges come from the stored surface, so a sweep's error never opens a gap.
  - **Oracles:** a quarter-circle path against P4-24's part turn, as a point set;
    a pipe with a hole has genus 1; a helix passes the checks; the volume equals
    the area times the path's length when the path runs through the profile's
    centroid, within the tolerance times the surface area.
  _Depends on: P4-17, P4-23._

### End of the phase

- [x] **P4-32. Acceptance: every operation through saving and loading.** _Phase 4 is not done
  without this._
  - Save, load and compare a body from each of: extrude (box, cylinder, spline
    profile, with a hole), revolve (part turn, washer, sphere, cone, domed
    cylinder), ruled, loft (smooth, sharp, point end) and sweep; and a sheet from
    one of them.
  - "The same body" is PR #89's rule, with these added: spline knots, weights and
    control points are bit for bit the same; fitted p-curves are compared as
    paths on the surface, within the import tolerance; markers are the same.
  - Tests and golden files only. A fault found here is its own fix, in the operation.
  - The round-trip comparison is a test helper that phase 5 will use too.
    _Depends on: P4-22 to P4-30._

- [x] **P4-33. Hard inputs, and the validation case.**
  - design.md's case: a loft through spline sections, meeting a neighbour with
    G2, with a region of high curvature and an end that collapses. At least one
    section is fitted from dense points with task 32, as design.md asks.
  - A corpus with its current answers recorded, as in task 14b: nearly equal
    knots, nearly coincident sections, sections a tolerance apart, a circle
    lofted to an ellipse-like section at another speed, a profile on the axis,
    weights far apart, models far from the origin.
  _Depends on: P4-12, P4-15, P4-29, P4-30._

---

## Phase 5 — boolean operations, first version

Union, intersection and subtraction of solids made of planes and cylinders, at any
angle, with shared, coincident and tangent faces. design.md's Boolean operations
section has the choices. How it works, the errors, the oracles and the later stages
(voids, sheets, spheres, cones, tori, splines and real files) are in
[drafts/phase-5.md](drafts/phase-5.md). Where it differs from this file, this file
holds.

- **Can start** once the tasks each one names are done. It needs phase 3 and the
  shared tracks. From phase 4 it needs P4-20 only, and only if P5-1 chooses
  counting. So it can run beside phase 4.
- **Labels** are the draft's. P5-8 is dropped: S8 and S9 do what it was for. P5-44
  onward are the later stages, except for P5-72, which closes this version.
- **A refusal is a stage.** A case that isn't handled yet returns a typed error that
  names the entities, never a wrong body.
- **Stage 2 alone isn't useful.** Users make flush and stacked faces first, so the
  version is done at the end of stage 3.
- **Recheck the sizes** before starting, least certain P5-7, 15, 22, 25, 26, 29, 36
  and 38. Split any that pass 30 minutes.
- **Open the papers before citing them.** Section 10 of the draft lists the ones that
  nobody has read yet.
- **Breaker passes** follow P5-35 and P5-72.

### Stage 0: groundwork

- [x] **P5-1. Sewing, or building from known counts?** _Decision, time-boxed._
  Two ways to make the result body:
  - **Sew** (the default): split both operands in the working body, remove
    unwanted faces, join the free halfedges left along each imprint.
  - **Count**: the imprint gives every kept vertex, edge, loop and face, hence
    each shell's genus. Build each shell in a new body with MVFS, MEV, MEF and
    KEMH, and KFMRH where the genus isn't zero.

  Write both out by hand, as test code inside `topology` (a trial sew needs its
  private fields), for four results: two overlapping
  boxes; a box with a through hole (genus 1, a seam, faces with holes); a slab
  cut into two lumps; a box with a notch in one edge. No general algorithm, one
  PR, nothing in the public API.
  Choose **count** only if all of these hold:
  - it needs no operator beyond KFMRH;
  - the order of its calls follows a written rule that looks at pairings only,
    never at geometry;
  - whole faces and edges keep their IDs;
  - no case needs more temporary edges than the result has faces;
  - an untouched part of an operand needn't be rebuilt, or the cost of doing so
    is shown to be linear.

  Otherwise sew. If the four cases don't settle it in one PR, sew.
  **Oracle:** hand-counted V, E, F, L and genus for each; `validate()`.
  _Depends on: B1, B2, B3 (free halfedges, and the operator that removes a
  face), S2 (builders); P4-20 (the genus operator) if counting wins._

- [x] **P5-2. The contract.** _Decision._ The `intersect` crate, empty; in
  `kernel`, `Operation`, `BooleanOptions` (the tolerance, nothing else),
  `BooleanResult` and `BooleanError`, with the variants in section 4 of
  [the draft](drafts/phase-5.md), each naming the entities by stable ID. Operands
  are taken by value, and a failed call hands them back inside its error.
  Rejected: losing the caller's model on failure.
  Tests: each variant's message; the default tolerance.
  _Depends on: S0 (the `kernel` crate)._

- [x] **P5-3. Part of a curve.** A method on `Curve` and `Curve2` giving the same
  curve on a smaller range, with the parameter unchanged: `Line`, `Circle`,
  `Ellipse`, NURBS, and their 2D forms. An edge has one curve and no range of its
  own, so splitting one needs this.
  **Oracle:** equal points at equal parameters, bit for bit where no knot is
  inserted. Boundaries: a range equal to the domain; ends one ulp outside, an
  error; a length of exactly the tolerance, under and over.
  _Depends on: 26, G3 (ellipse)._

- [x] **P5-4. Nearest point on analytic shapes.** The parameters of the nearest
  point on `Line`, `Circle`, `Ellipse`, `Plane` and `Cylinder`, and the distance.
  An angle comes back in the domain given, whatever turn it is on.
  **Oracle:** points built by moving off the shape along its normal; brute-force
  sampling for the ellipse. Boundaries: a point on an axis or at a centre is a
  typed error; both sides of a seam; the ends of a domain.
  _Depends on: G3 (ellipse)._

- [x] **P5-5. Split an edge.** _Decision._ A `topology` operator that puts a
  vertex inside an edge, and its inverse. MEV only grows an edge from a corner.
  The caller gives the geometry of both halves; as in PR #14, the operator checks
  structure only. Decision: both halves are new edges with new IDs.
  Rejected: one half keeping the old edge, as the textbook operator does.
  **Oracle:** V and E up by one, the rest unchanged; split then join gives the
  same body, apart from IDs. Tests: a seam; a closed edge; a free edge; running
  out of IDs changes nothing.
  _Depends on: B2 (free halfedges in records and checks)._

- [x] **P5-6. Two bodies in one.** _Decision._ `topology`: copy a body into
  another, keeping every stable ID; copy with new IDs, returning the map; and give
  an entity a new ID, for a face that MEF split in place. `Body` can't be cloned
  today. Equal IDs in the two bodies are an error. Rejected: going through
  `BodyRecord`, which fails for a shape with no record and checks the
  transitivity of coincidence before the two bodies are joined.
  **Oracle:** compare records before and after, ID by ID. Tests: colliding IDs of
  the same and of different kinds; a retired ID is never found again.
  _Depends on: B2, T1, S2 (builders)._

- [x] **P5-6a. Parent records.** _Changes the record format._ Each entity may name
  the entities it came from, by stable ID, even ones that no longer exist. Saved with the body; absent in old files. Nothing in `validate()` reads
  them, except to refuse an entity that names itself.
  **Oracle:** JSON fixtures unchanged, byte for byte, when there are no parents;
  round trip when there are. Tests: none, one and two parents; a removed entity
  takes its record with it.
  _Depends on: P5-6._

- [x] **P5-7. Sew two free edges.** _If P5-1 chose sewing._ A `topology` operator
  that joins two free halfedges into one edge, merging their end vertices where
  needed, and joining two shells into one or adding a handle. Its inverse cuts an
  edge open. The caller says which vertices and edge survive; nothing is compared
  by position.
  **Oracle:** Euler-Poincaré for open shells after every call; a box sewn from six
  squares; a torus from one square; sew then cut. Tests: halfedges running the
  same way refused; the last of a fan closes it; a join that would pinch a vertex
  refused; seeded random sequences. If P5-1 chose counting, this task is not
  needed, except that import repair then writes the sewing it needs. It never makes the
  genus operator: that is P4-20's.
  _Depends on: P5-1._

- [x] **P5-9. Measure a body, in test support.** The integral of a function over a
  face: by Green's theorem, around its loops in (u, v). From it come volume, area
  and the solid angle seen from a point, which is 4π inside and 0 outside and so
  tells membership. Uses shape evaluation and nothing from `intersect` or
  `kernel`.
  **Oracle:** box, cylinder, a box with a hole; unchanged by a rigid motion; an
  integer-cornered box gives its volume exactly (`==`).
  _Depends on: S2 (builders)._

- [x] **P5-10. The cell and membership oracles, in test support.** The draft's section 6:
  box cells, with lumps, cavities, χ and non-manifold detection; "inside" from a
  primitive's parameters and placement; seeded generators of placements.
  **Oracle:** hand-counted cases: touching at a face, an edge and a vertex; a
  cavity; a ring of cells with genus 1.
  _Depends on: S2 (builders), G2 (transform a body)._

### Stage 1: planes and cylinders, as surfaces (`intersect`)

- [x] **P5-11. Results, and a checker for them.** What intersecting two surfaces
  returns: nothing; curves, each with its p-curves, its error and whether it is
  closed; isolated points; touching curves; crossing points; or the same surface.
  In test support, a checker that samples a result densely: points on both
  surfaces, p-curves on the 3D curve, and no branch missing compared with a sign
  grid. Analytic surfaces only, so it needs nothing from NURBS.
  **Oracle:** the checker rejects results damaged by hand, one per rule.
  _Depends on: P5-2, P5-4._

- [x] **P5-12. P-curves of an intersection curve.** _Decision._ Closed form where
  one exists: a line or circle on a plane or cylinder, an ellipse on its plane.
  The closed forms are G4's, in `geometry`, and this task uses them. Otherwise the shared fit, S7, at the
  curve's parameter, with its error. Rejected: a second copy of the closed forms
  (G4's decision). Also rejected: an exact cosine p-curve type. design.md
  chose fitting, and a type for one pair of surfaces costs a record.
  **Oracle:** `v0 + A cos t` for the ellipse. Boundary: an error at, under and
  over the tolerance asked for.
  _Depends on: P5-11, T1, S7, G3, G4._

- [x] **P5-13. Plane with plane and with cylinder.** Closed forms: a line; a
  circle; an ellipse; two lines; one touching line; nothing; the same surface. The
  rule for each case is stated as a distance across the faces' extent, not a bare
  angle, so that "parallel" means the gap stays under tolerance where it matters.
  **Oracle:** the checker; plane equations solved by hand. Boundaries: a plane at
  exactly the tolerance from touching, and either side; tilts of 1e-12, 1e-11,
  1e-10 and 1e-5 rad; a very long ellipse, whose box outgrows the faces.
  _Depends on: P5-12._

- [x] **P5-14. Cylinder with cylinder, closed forms.** Parallel axes: two lines,
  one, or none. One axis: the same surface, or nothing. Equal radii with axes that
  meet: two ellipses, with their two crossing points marked.
  **Oracle:** the checker; the lens's corner angles. Boundaries: centre distance
  against `r1 + r2` and `|r1 − r2|`; radii that differ by the tolerance; axes that
  miss by the tolerance.
  _Depends on: P5-13._

- [x] **P5-15. Cylinder with cylinder, general.** _Decision._ On each ruling of one
  cylinder the other is met where a quadratic is zero. That formula is
  sampled and fitted. If every ruling of one cylinder meets the other, the curve
  has two smooth branches in its angle. If not, it is one closed loop with two
  turning points, where the square root has infinite slope. There,
  `angle = middle + half·cos s` makes it smooth in `s`. Swapping the cylinders must
  give the same points. Decision: how closeness between samples is bounded.
  **Oracle:** the checker, whose distance to a cylinder is closed form; the curve
  for axes that meet at right angles. Boundary: a discriminant whose smallest value
  is just above zero, at zero (`SingularIntersection`) and just below.
  _Depends on: P5-12, P5-14, 32._

- [x] **P5-16. Edge curve with a plane or cylinder.** Lines, circles and ellipses.
  Returns parameters, points, whether each crosses or touches, or "lies in it".
  **Oracle:** roots chosen first, curves built through them. Boundaries: two roots
  merging into one; a root exactly at an end; a line inside the surface to within
  tolerance.
  _Depends on: P5-4, P5-11._

- [x] **P5-17. Fitted edge curve with a plane or cylinder.** A result of one
  boolean has spline edges, so a second one needs this. Isolate roots with the
  convex hull of each Bézier piece, then refine. A step budget gives
  `BudgetExceeded`.
  **Oracle:** an analytic curve written as NURBS gives P5-16's points; a spline
  with known roots. Boundaries: a root at a knot; a double root; hulls that just
  touch the tolerance band.
  _Depends on: P5-16, 26._

- [x] **P5-18. Is a point in a face?** In `kernel`: inside, outside, on an edge or
  on a vertex. Exact for straight-sided loops. Tolerant for curved ones, with
  distance to the boundary measured in 3D, since (u, v) has mixed units. Seams and
  holes included.
  **Oracle:** shapes with a closed-form inside; P5-9's integral. Boundaries: the
  tolerance from an edge and from a vertex; a ray through a corner.
  _Depends on: P5-4, S8._

### Stage 2: solids that cross cleanly (`kernel`)

Coincident, tangent and singular cases return their errors here.

- [x] **P5-19. Preconditions.** Both bodies are solids; pass `validate()` and the
  geometric check at the operation's tolerance; no tolerance over the growth limit;
  no shared IDs; the model's size; and the guard band between each operand's
  vertices. `numeric` gains "within, or exactly at" beside the strict
  `coincident`, since design.md wants separation of **more than** 100x.
  **Oracle:** distances built from exact sums of squares (3-4-5 triangles).
  Boundaries: exactly 100x is refused (`<=`), one ulp over is accepted; a size of
  exactly 1e11 tolerances is accepted (`<=`), one ulp over is refused.
  _Depends on: P5-2, P5-6, T1, T2, B4, S3 (validity check)._

- [x] **P5-20. The hard-case corpus, before the algorithm.** Like task 14b: cases
  with their expected answer and, until the pipeline exists, their current one.
  Faces coincident and at 0.5, 1, 2, 10, 100 and 101 tolerances apart; tangent
  cylinders; a corner on an edge; slivers; operands at 1 km; a rotated copy of each.
  **Oracle:** P5-10, or a closed form stated beside the case.
  _Depends on: P5-9, P5-10, P5-19._

- [x] **P5-21. Which faces can meet.** Face boxes, grown by the tolerances, and the
  pairs that overlap. A face's box comes from its edges and surface, not from the
  surface's whole domain.
  **Oracle:** all pairs, by brute force. Boundary: boxes exactly the tolerance
  apart count as overlapping (`<=`).
  _Depends on: P5-19._

- [x] **P5-22. New vertices.** _Decision._ Every edge of one body against the faces
  it can meet in the other, keeping points inside the face or on its boundary. Join
  points that coincide with each other or with old vertices, using the same
  predicate as `validate()`. A joined vertex takes the old position if there is
  one (A's, if both bodies have one), and a tolerance that covers the rest. A chain that isn't transitive is
  `AmbiguousVertices`. Rejected: averaging positions, which moves existing geometry.
  Boundaries: A near B, B near C, C at exactly the tolerance from A, under and over;
  a tolerance at the growth limit (`<=` allowed) and over it; points of the two
  bodies exactly 100x the tolerance apart (`GuardBandViolation`) and one ulp over.
  **Oracle:** crossings of two boxes written down as coordinates.
  _Depends on: P5-16, P5-17, P5-18, P5-21._

- [x] **P5-23. New arcs.** For each face pair: intersect the surfaces, cut each
  curve at P5-22's vertices on it, keep arcs whose midpoint is inside both faces.
  One arc is one object, shared by both bodies. An end with no vertex is an internal
  fault and an error, never dropped.
  **Oracle:** arcs of box pairs listed by hand. Tests: a curve through a hole; whole
  closed curves; a curve that crosses a seam. Boundary: an arc as long as the
  tolerance.
  _Depends on: P5-13, P5-22; P5-14 and P5-15 for pairs of cylinders._

- [x] **P5-24. Split the edges.** Cut each edge at its new vertices; the pieces
  share the parameter of their p-curves.
  **Oracle:** counts; the geometric check. Tests: several cuts in any order give the
  same body; a cut at an existing vertex does nothing; a seam.
  _Depends on: P5-3, P5-5, P5-22._

- [x] **P5-25. Split faces along open chains.** Arcs that start and end on a face's
  boundary, added one by one with MEV and MEF. At a vertex with several corners,
  the corner is found from the directions in (u, v): exact for lines, tolerant for
  curves. A tie is `TangentContact`. Both pieces get new IDs.
  **Oracle:** areas of the pieces add up to the face's. Tests: two crossing chains;
  a cylinder cut across, seam to seam, and along; a chain between two loops of one
  face. Boundary: directions exactly the angular tolerance apart.
  _Depends on: P5-6, P5-23, P5-24._

- [x] **P5-26. Split faces along closed curves, and place the holes.** A curve
  inside a face is made with a temporary edge, a closed MEF and KEMH. A hole goes to
  the piece that contains it, by PR #22's join, split and cut.
  **Oracle:** areas. Tests: a disc in a square; nested curves; a hole on each side of
  a cut; no temporary edge is left.
  _Depends on: P5-18, P5-25._

- [x] **P5-27. Is a point in a solid?** A ray and the faces it hits: inside, outside,
  or on. A ray that passes within tolerance of an edge, a vertex or a tangent is
  dropped for the next of a fixed list; when the list runs out, `BudgetExceeded`.
  **Oracle:** P5-9's solid angle; membership. Boundaries: a point at the tolerance
  from a face; every ray of the list blocked in turn.
  _Depends on: P5-16, P5-18._

- [x] **P5-28. Classify and select.** Connected groups of faces, bounded by arcs; one
  well-inside point of each is tested. A second point from each group must agree, or
  it is an error. Then the table: which groups each operation keeps. Only faces are
  classified: the edges and vertices follow from them.
  **Oracle:** membership for every group; the whole table, entry by entry.
  _Depends on: P5-26, P5-27._

- [x] **P5-29. Assemble, with history.** _Decision._ P5-1's method. Each arc must have
  no kept sides or exactly two, running opposite ways; four is `NonManifoldResult`.
  Empty and several-shell results. Pieces record their parents (P5-6a), and the
  result carries P6-1's account by stable ID: kept, moved,
  piece, merged or made for each entity of the result, and one fate for each operand
  entity. An intersection edge names its two operand faces, not the pieces beside it.
  Decision: the rule that decides which entity is which when two become one.
  The new one gets a new ID and records both parents.
  If it is too large, history is a second PR.
  **Oracle:** every entity of the result has exactly one origin, and every operand
  entity one fate. Tests: the same body whatever order the operands were built in.
  _Depends on: P5-6a, P5-7, P5-28, S1 (invert), P6-1 (the account)._

- [x] **P5-30. The check before returning.** `validate()`; the geometric check (S3);
  and S9's check that each shell is the right way out, shell by shell, by the sign
  of its volume. A ray from outside (P5-27) stays in the tests, as a second
  opinion. Before voids are modelled (V1), S9's check calls a negative shell a fault, so this task asks
  S9 for each shell's signed volume first: a negative one in the result of a
  boolean is a cavity, `VoidResult`.
  **Oracle:** bodies damaged by hand, one per rule; the one box pair in 2197 with a
  cavity.
  _Depends on: P5-27, P5-29, S3 (validity check), S8, S9._

- [x] **P5-31. The save and load round trip, as a test helper.** The draft's section 8, used by
  every end-to-end task from here on.
  **Oracle:** P5-9 on both sides, and counts.
  _Depends on: P5-9._

- [x] **P5-32. Boxes, end to end.** Every relation of the 2197 where no faces, edges
  or vertices touch, with all three operations; then rotated boxes.
  **Oracle:** cells; identities of volume, area and χ; membership. Round trip.
  _Depends on: P5-10, P5-20, P5-30, P5-31._

- [x] **P5-33. Box and cylinder.** Blind hole, through hole (genus 1), boss, a cut at
  an angle. The first fitted p-curves in a body.
  **Oracle:** closed-form volumes; genus. Round trip for square cuts at once.
  _Depends on: P5-32._

- [x] **P5-34. Two cylinders.** Parallel; unequal, crossing; partly piercing.
  **Oracle:** lens; the one-variable integral; identities. Round trip for splines.
  _Depends on: P5-33._

- [x] **P5-35. Random pairs, and chains.** Seeded placements; chains of ten booleans,
  in which tolerances stay under the limit or the call fails cleanly;
  `A − (B ∪ C)` against `(A − B) − C`.
  **Oracle:** identities and membership.
  _Depends on: P5-34._

- [x] **P5-74. The boolean is public.** `kernel::boolean`, the report of its result,
  and a public fault for every failure of a step.
  **Oracle:** closed-form volumes of boxes and a drilled plate; the report's checker;
  every refusal hands both operands back unchanged. **Boundary:** a gap of 100
  tolerances is refused, one just over is accepted.
  **Decision:** the public names, and the fault for each private failure.
  _Depends on: P5-35._

### Stage 3: touching and coincident

- [x] **P5-36. Curve with curve.** On a shared plane or cylinder: crossings, touches
  and overlapping stretches of lines, circles, ellipses and fitted edges. First
  needed here. Closed forms and fitted curves may be two PRs.
  **Oracle:** crossings chosen first. Boundaries: touching at the tolerance; an
  overlap as long as the tolerance; end to end.
  _Depends on: P5-17._

- [x] **P5-37. Edges and vertices on faces.** An edge lying in a face, along an edge,
  or a vertex on either. The arc is then the existing edge, not a new curve.
  **Oracle:** cells. Boundary: an edge at the tolerance from the face at one end.
  _Depends on: P5-32, P5-36._

- [x] **P5-38. Faces on one plane.** Overlapping faces are split by each other's
  edges. Where they overlap there is one region, facing the same or the opposite
  way, and selection keeps one copy or none. Lifts `CoincidentFaces` for planes.
  **Oracle:** cells. Tests: flush, stacked, partly overlapping, with holes. Boundary:
  offsets of exactly the tolerance.
  _Depends on: P5-37._

- [ ] **P5-39. Faces on one cylinder.** The same, with seams that don't line up.
  **Oracle:** volumes of stacked and turned cylinders. Boundaries: radii and axes off
  by the tolerance.
  _Depends on: P5-38._

- [x] **P5-40. All 2197 box pairs.** Every relation, all three operations, with the
  expected error where one is due. `A ∪ A = A`, `A − A` empty, using a copy with new
  IDs.
  **Oracle:** cells.
  _Depends on: P5-38._

- [ ] **P5-41. Tangent faces.** A plane or cylinder touching a cylinder along a line.
  Touching from outside doesn't change a subtraction; a union or a wall thinned to
  nothing is `NonManifoldResult`.
  **Oracle:** closed-form volumes; the expected error from the configuration.
  Boundary: the tolerance from touching, both sides.
  _Depends on: P5-39._

- [ ] **P5-42. Branches that cross.** Two equal cylinders crossing: four arcs meet at
  two points. Lifts `SingularIntersection` for cylinders.
  **Oracle:** `16r³/3`; identities. Boundary: radii that differ by the tolerance, where
  the curve changes shape.
  _Depends on: P5-41._

- [ ] **P5-43. A larger tolerance, asked for.** The caller may raise the operation's
  tolerance so that near misses merge. Each merge and its distance is in the result.
  Our answer to OpenCascade's fuzzy option.
  **Oracle:** P5-20's offsets give the answer of the exactly coincident case. Boundary:
  an offset of exactly that tolerance stays apart (`<`).
  _Depends on: P5-39._

- [ ] **P5-72. Audit of comparisons.** As task 19 did: every comparison in
  `intersect` and `kernel`, exact or tolerant, with its reason. It runs again when
  the later stages are done.
  **Oracle:** every comparison of two `f64`s in both crates is in the list.
  _Depends on: P5-35, P5-40, P5-42, P5-43._

---

## Later phases (not yet decomposed)

Decompose only when the phase before it is done — sizing tasks accurately
needs the code that precedes them to exist.

- **Phase 5's later stages.** Voids, sheets, the other analytic surfaces, spline
  faces and real files. Draft: [drafts/phase-5.md](drafts/phase-5.md), from stage 4.
- **Features phase — chamfers, fillets, offsets, shelling and draft.** After
  booleans and before the feature tree. Draft:
  [drafts/phase-features.md](drafts/phase-features.md).
- **Phase 6 — feature tree.** Parametric DAG, replay, persistent naming. Draft:
  [drafts/phase-6.md](drafts/phase-6.md).
- **Phase 7 — tessellation.** B-rep → triangle mesh; then rendering. Draft:
  [drafts/phase-7.md](drafts/phase-7.md).
