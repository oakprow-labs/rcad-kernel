# Tracks before and alongside phase 4 (draft)

**B1-B4, B7, T1, T2, S0-S3, S7 and G3-G7 are in plan.md since PR #105,** and where
the wording differs plan.md holds. The rest is still a draft.

**Draft, not approved.** Proposed text for [plan.md](../plan.md). Nothing here
is a task until the owner approves it and it is pasted there. Checked against
the code at `c8c4d0b`. Labels are provisional; plan numbers are given when the
tasks are added.

| Label | Track |
|---|---|
| B | free halfedges and body kind |
| T | tolerance on vertices and edges |
| G | sphere, cone, torus, ellipse, transforms |
| S | shared groundwork: invert, test bodies, geometric check |
| V | several shells: separate pieces and voids |
| R | import repair |
| M | mass properties (**proposed, not agreed**) |
| N | queries: point in solid, closest point, distance (**proposed, not agreed**) |

P4-\*, P5-\* and F\* are tasks of [phase-4.md](phase-4.md),
[phase-5.md](phase-5.md) and the features phase. Q1 to Q17 are the questions in
[design-changes.md](design-changes.md), under its numbers. TR-1 and so on are
asked only here. A task that assumes an answer says so.

"(source to confirm)" marks a claim nobody has checked against a published
source. Such a claim must be checked before it is cited in decisions.md or
relied on in code.

Contents:
1. [Summary and order](#1-summary-and-order)
2. [Text for the top of plan.md](#2-text-for-the-top-of-planmd)
3. [The tasks](#3-the-tasks)
4. [File formats](#4-file-formats)
5. [Parity with open kernels](#5-parity-with-open-kernels)
6. [Note for phase 7](#6-note-for-phase-7)
7. [Review findings addressed](#7-review-findings-addressed)
8. [Contradictions found](#8-contradictions-found)
9. [Questions for the owner](#9-questions-for-the-owner)

---

## 1. Summary and order

**Before phase 4 starts: 23a and B1-B3.** Its curve and surface tasks need only
phase 3. B1-B3 unblock its first topology tasks (P4-18, P4-20). Everything else
is needed before a named task, not before the phase.

**Order, by what unblocks most:**
1. **23a** (records crate). Pushed, not merged, and cut from an old dev: it
   must take in the NURBS curves that landed since. Every new
   shape and every record change waits for it.
2. **B1-B4, then T1-T2, then S3.** All change `entities.rs`, `record.rs` or
   `validate.rs` in `topology`, so they run one after the other. Phase 4's body
   builder (P4-21) and phase 5's first checks (P5-19) wait for the whole chain.
3. Beside it, in other crates: **S2**, **G1** and **G3-G7** in `geometry`,
   and phase 3's remaining tasks in `nurbs` and `fit`.
   **S7** follows task 32 at once, because three tracks wait for it.
4. Then whatever the next phase 4 or 5 task waits for (below).

### What each stage waits for

| Stage | Must be done first | Why |
|---|---|---|
| Phase 4 curves and surfaces (P4-1 to P4-17) | 23a, and phase 3's own tasks | no bodies involved |
| P4-18 and P4-20: marker, genus operator | B1-B3; S1 for P4-18 | their operators must know free halfedges |
| P4-19: markers in the checks | T1, T2, S3 | it extends both |
| P4-21: first bodies | B4, T1, T2, S1, S2, S3 | sheets, checks, tests |
| P4-26a: spline side beside a cylinder | S7, T1, T2 | the only fitted p-curve in phase 4 (Q4) |
| P4-27: cones, spheres, tori | G5, G6, G7 | splines until then (answer A1) |
| Phase 5 start (P5-1 to P5-10) | B1-B4, T1, T2, S2, G1-G3 | |
| Phase 5 planes and cylinders (P5-11 to P5-35) | also G4, S1, S3, S7, S8, S9 | fitted edges on cylinders; invert B; judge the result |
| Phase 5 cavities (P5-48) | V1 | refused until then (answer C6) |
| Phase 5 sheets (P5-49, P5-50) | B1-B4 | refused until then (answer C6) |
| Phase 5 cone, sphere, torus (P5-56 to P5-59) | G5-G7, P4-19 | surfaces, p-curves, poles |
| Phase 5 NURBS faces (P5-60 to P5-70) | 28, S7 | splines, fitted p-curves |

### Tasks that two drafts could claim

| Task | Recommended owner |
|---|---|
| Operator that removes a face and leaves free halfedges | **B3** here. Phase 5 has none, and needs it to drop unwanted faces |
| Genus operator (KFMRH) | **P4-20.** It depends only on B3, so it can run before the rest of phase 4 if P5-1 or a torus test body wants it first. P5-7 then never makes it |
| Split an edge | **P5-5** |
| Sew two free edges | **P5-7** if P5-1 chooses sewing. R2 needs it either way, so if P5-1 chooses counting, R2 writes it |
| P-curve fit (C11) | **S7** here, one task. P4-26a, P5-12 and R2 use it |
| Closed-form p-curves | **G4** here. P5-12 uses it and drops that part |
| Winding of mixed and spline loops (Q10) | **S8** here. **P5-8 is dropped** |
| A solid is the right way out (Q10) | **S9** here, shell by shell. P5-30 uses it |
| Which shell is a cavity | **V1** here stores it. P5-47 keeps only the check that a void is inside its outer shell, which needs P5-27 |
| Nearest point on a shape; point in face; point in solid | **P5-4, P5-18, P5-27.** N here is only the public API over them |
| Volume and area, for callers | **M** here. P5-9 stays in test support: an oracle must not use the code it judges |
| Finding creases | **P4-5.** R5 uses it |

### What can run in parallel

| Lane | Files it changes | Tasks, in order |
|---|---|---|
| Topology | `topology` | 23a, B1, B2, B3, B4, T1, T2, S1, S3a, S3b, S8, M1, S9, V1 |
| Geometry | `geometry`, `records` | after 23a: G1, G3, G4, G5, G6, G7; G2 touches `topology` |
| Splines | `nurbs`, `fit` | 26, 27, 28, 29, 31, 32, then S7; 33 |
| Test support | new crate | S2 at any time; extended by B4, G2, G5-G7 |

At most three PRs are open at once, so a lane is a choice of what to pick
next, not a promise of five PRs at a time. S1 and S2 can move earlier in their
lanes whenever P4-18 or P4-21 is next.

### Fit with phase 3

| Phase 3 task | What here waits for it |
|---|---|
| 23a records crate | G3, G5-G7 (record variants); B1 and T1 only to avoid a conflict in `record.rs` |
| 27 surfaces | Shares G5's decision on `Surface::normal` near a pole: whichever lands first makes it for both |
| 31, 32 fitting | S7, after 32 |
| 29 G2 measure, 33 surface fitting | nothing here |

---

## 2. Text for the top of plan.md

Proposed, to go after the paragraph on sizes:

> **Saving and loading is where the roadmap leads.** Whatever the kernel can
> model, it can save to its JSON records and load back. A new shape type, body
> kind or operation is complete only when its results round-trip through saving
> and loading: in its own task, or in a named follow-up task that its phase
> waits for. Until then saving is a typed error that names what can't be
> written. What the records cannot carry is listed, never dropped silently. STL
> and 3MF are one-way outputs, not a substitute.

---

## 3. The tasks

### B. Free halfedges and body kind

Today every edge has two halfedges and each belongs to a face, so a surface
with a boundary edge can't be stored. Open surfaces are built as two-sided
sheets.

The count with boundaries, where `B` is the number of boundary cycles:

```
V − E + F + B − (L − F) − 2(S − G) = 0
```

It is the design's formula with each boundary cycle counted as if a face
closed it. A one-sided square: `4 − 4 + 1 + 1 − 0 − 2 = 0`. It needs a
design.md edit.

- [ ] **B1. A halfedge may have no face.** _Decision._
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

- [ ] **B2. Free halfedges in records and `validate_structure()`.**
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

- [ ] **B3. Operators that remove and add a face at a boundary.** _Decision._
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
    one face. If the review is too long, the set is a second PR, before P5-1's
    trial.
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

- [ ] **B4. Body kind.** _Decisions._
  - `BodyKind { Solid, Sheet }`, non-exhaustive, on `Body`. A new body is a
    solid; `Body::set_kind` changes it. In records, left out for a solid, so
    existing JSON is unchanged and old bodies load as solids.
  - `validate()` reports a solid with a free edge and names the edge.
    `validate_structure()` doesn't, so a solid can be built face by face.
  - A sheet's outward side is its front, as `same_sense` gives it.
  - **Decision:** the kind is stated, and the boundary is computed; neither
    is inferred from the other. Rejected: inferring the kind from free edges,
    which turns a solid with a gap into a sheet without a word.
  - **Decision:** a sheet with no free edge is allowed (TR-1).
  - **Oracle:** the truth table kind × boundary, on the hand-written records
    of B2. One free edge is the boundary case: a solid fails with exactly one.
  _Depends on: B3._

- [ ] **B7. One-sided sheet fixtures.** _Assumes Q6._
  - The `square_sheet` example, its JSON fixtures and `usage.md` become
    one-sided sheets with one face. Keep the old JSON as a test that earlier
    files still load.
  - A two-sided sheet stays legal in `topology`: it is what the Euler
    operators pass through. It is no longer how a finished sheet is stored.
  - Changes expected values in existing tests: log in test-changes.md, flag.
  - **Oracle:** counts of the new sheet by hand; the old JSON still loads.
  _Depends on: B4._

### T. Tolerance on vertices and edges

design.md already says tolerance belongs to entities (Tier 2). The code has
one `Tolerance` passed in by the caller.

- [ ] **T1. Storage, setters and records.** _Decisions._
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

- [ ] **T2. Checking with mixed tolerances.** _Decisions._
  - **Comparison.** Two vertices are compared at the larger of their
    tolerances. A vertex and the end of an edge's curve are compared at the
    larger of the vertex's and the edge's. Strict `<`, as `coincident` is now.
  - **Growth limit.** A named constant in `numeric`, provisionally **10** times
    the session tolerance, well inside the 100x guard band. A value `<=` the
    limit passes; above it, `validate()` reports the entity. Checked before
    coincidence. "Session tolerance" here is the one passed to `validate()`:
    the tolerance of the model being worked on (Q1). Provisional until tried on
    real files.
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

### G. Sphere, cone, torus, ellipse and transforms

Rules for every shape in this track:
- Each adds its variant to the `records` crate, with a JSON round trip.
- Each passes `shape-checks`, and has an oracle in its implicit equation,
  which shares nothing with the parametric form.
- `S_u × S_v` points away from the solid side (outward for a whole sphere,
  torus or cone), as `Cylinder` does.
- Each documents its seams: a full turn has its ends on one edge used twice.
- `GeometryError` is not non-exhaustive today, so a new variant is a breaking
  change. Flag it the first time.

- [ ] **G1. Rigid transforms of shapes.** _Decision._
  - `RigidTransform` in `geometry`: rotation and translation, stored as a
    `Frame`. Composition and inverse.
  - A required method on `Curve` and `Surface` returns the moved shape, with
    the same parameters. P-curves never change.
  - Scaling and mirroring are not included: a mirror would make right-handed
    frames left-handed. Listed as a later task, not a non-goal (section 5).
  - **Decision:** a `Frame`. Rejected: a 4x4 matrix, which admits shears and
    drifts from a rotation.
  - **Decision:** a trait method. Rejected: matching on records, which fails
    for a shape with no record; and a wrapper shape, which hides the type that
    every "is it a plane" test looks for.
  - **Oracle:** `moved(S)(u,v)` equals the transform applied to `S(u,v)` with
    plain arithmetic in the test; a quarter turn with exact coordinates; a
    transform then its inverse returns the points within a stated error.
  _Depends on: 23a._

- [ ] **G2. Transform a body.**
  - `Body::transform` moves every vertex, curve and surface. Same structure,
    IDs, kind, tolerances and p-curves. If a shape fails, the body is
    unchanged.
  - **Oracle:** every pairwise distance between vertices is unchanged within a
    stated error; `validate()` passes; a box moved by whole millimetres has
    exactly the expected coordinates.
  - **Boundary:** translation far enough that rounding reaches the linear
    tolerance is an error. State the limit; just under passes.
  _Depends on: G1, T1._

- [ ] **G3. `Ellipse` and `Ellipse2`.** _Decision._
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

- [ ] **G4. Closed-form p-curves in `geometry`.** _Decision._
  - One public function: given a curve and a surface, the exact p-curve at the
    edge's parameter, or "no closed form". Includes a rule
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

  - **Decision:** in `geometry`, so that booleans and phase 4 share it.
  - **Oracle:** the surface at the p-curve equals the curve at many
    parameters, by each side's own evaluation.
  - Cases for G3 and G5-G7 are added as those shapes land.
  _Depends on: G3._

- [ ] **G5. `Cone`.** _Decision._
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

- [ ] **G6. `Sphere`.**
  - Frame and radius; `u` the longitude, `v` the latitude in `[−π/2, π/2]`.
  - Normal undefined where `R·cos v <=` tolerance, by task 21's rule.
  - **Oracle:** `|P − C| = R`; the normal is `(P − C)/R` away from the poles;
    area of a band between two latitudes.
  - **Boundaries:** `v` at each pole; just past it is refused; `R·cos v` at,
    under and over the tolerance.
  - A whole sphere as a body is one face with a seam and a collapsed side at
    each pole (`V=2, E=1, F=1`). It needs the marker (P4-18, P4-19).
  _Depends on: G5 (its decision)._

- [ ] **G7. `Torus`.** _Decision._
  - Frame, major and minor radius, two angles. Both directions can have a
    seam: a whole torus is `V=1, E=2, F=1`, genus 1.
  - Minor radius strictly below major, by more than the tolerance: at exactly
    the tolerance the inner circle is a point by task 21's rule, so `<=` is
    refused. This is the opposite of the usual extent rule; state it.
  - **Decision:** refuse tori that touch or cross themselves, by a typed
    error. Rejected: accepting them, since the surface crosses itself.
  - **Oracle:** implicit equation; area `4π²Rr` by a sum in the test.
  _Depends on: G5 (its decision)._

### S. Shared groundwork

- [ ] **S0. The `kernel` crate, empty.**
  - Over `topology`, where bodies are built and checked as a whole. Its place in
    design.md's crate layout is design-changes.md 2.14.
  - A task of its own so that phases 4 and 5 can start in either order.
    Rejected: the first of P4-21 and P5-2 makes it, which leaves two tasks that
    might.
  - **Tests:** it builds on every CI target.
  _Depends on: approval of the crate layout._

- [ ] **S1. Invert a body.** _Decision._
  - Turn a solid inside out in one step: flip every face's sense and reverse
    every loop. Flipping the sense alone fails `validate()` with
    `WrongLoopWinding`.
  - Curves, surfaces and p-curves are untouched, and every entity keeps its
    ID. Each halfedge stays on its face with its p-curve; `next` and `prev`
    swap, and its origin becomes its twin's old origin. Free cycles reverse
    too. A marker moves to the halfedge that now starts at its corner; P4-18
    does that if this lands first.
  - Phase 5's subtract uses it. It is also R3's tool for a whole shell.
  - **Decision:** whole body only. Rejected: reversing one face, which breaks
    pairing with its neighbours; and exchanging loops and p-curves between
    twins, which changes which ID is on which face.
  - A solid turned inside out passes `validate()`: no check today says which
    side is outside. S9 adds one.
  - **Oracle:** the signed volume of a box from the test's own triangles
    changes sign; inverting twice gives the same record, bit for bit.
  _Depends on: B2._

- [ ] **S2. Bodies for tests.** _Decision._
  - An unpublished crate, as `shape-checks` is, that builds a box, a cylinder,
    a block with a hole, half a cylinder and, once B4 is in, a sheet, from sizes
    and a placement. G2, G5, G6 and G7
    add placed bodies, frustum, sphere and torus.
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

- [ ] **S3. Geometric validity check.** _Decisions. Two PRs._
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
  - Distances are strict `<`, matching `coincident`.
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

- [ ] **S7. Fit a p-curve at its edge's parameter.** _Decisions. The one task
  for answer C11._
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
    analytic surface (P5-4 or G4's formulas). A search on a spline surface
    needs P5-62, so that is a second PR.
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
  _Depends on: 32. Second PR also on P5-62._

- [ ] **S8. Winding of every loop.** _Decisions; assumes Q10. Two PRs. Replaces
  P5-8._
  Checked in the code: `winding()` in `validate.rs` judges loops of `Line2`,
  and a single `Circle2`. It returns "can't judge" for anything else, and the
  body passes. Phase 4's caps have spline p-curves, and most faces a boolean
  makes mix lines and arcs.
  - **S8a: lines, arcs and ellipses.** Signed area in `(u, v)`, closed form for
    each piece, with a bound on rounding. An area `<=` its bound is a fault:
    too thin to judge.
  - **S8b: splines.** The same by quadrature on each Bézier piece: exact up to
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

- [ ] **S9. A solid is the right way out.** _Decision; assumes Q10._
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

### V. Several shells: separate pieces and voids

`Body` can hold several shells, but nothing says whether a second one is a
separate piece or a cavity. Phase 5 needs separate pieces in its first
version (Q9: a subtract can cut a slab in two) and voids later (C6).

- [ ] **V1. Which shell is outer.** _Decisions; assumes Q9._
  - Each shell of a solid is outer, or a void with a link to its outer shell.
    Set by the caller, as the kind is. Left out of records when every shell is
    outer, so existing JSON is unchanged.
  - A void's faces point into the cavity, away from the material.
  - `validate()` checks the links: a void's shell is an outer one, and an outer
    shell is in no other. S9 checks the sign of each volume against its role.
  - Whether a void really is inside its outer shell needs point-in-solid: that
    is P5-47, which keeps only this.
  - **Decision:** the role is stored. Rejected: working it out from geometry
    each time, which can be too close to call.
  - **Decision:** one body may hold several separate pieces. Rejected: one
    piece per body, since an operation would return a varying number of bodies
    and their shared history would have no home.
  - **Oracle:** a box in a box: volume by subtraction; the inner box the wrong
    way round is reported; S1 on that shell's own body fixes it.
  - Note: S1 inverts a whole body, so the test inverts the inner box before
    copying it in (P5-6), or loads a hand-written record.
  _Depends on: B4, S9._

### R. Import repair

Asked for by the caller, never part of a normal import, which stays strict.
It may join faces whose edges nearly meet, correct flipped faces and loops,
remove edges and slivers smaller than the tolerance, and split faces at
creases. It may not fill in missing faces, guess what was meant, repair
meshes, or change anything without saying so.

It waits for T and S3, and must not hold up phase 4.

Every task below has three tests of the same form:
- damage a valid body by a known amount, repair it, and compare with the
  original;
- at the limit, just under and just over;
- **nothing changes unreported:** compare the records before and after; every
  entity that differs is in the report, and every entry in the report is a
  real difference. One shared test helper, written with R1.

- [ ] **R1. The report and the call.** _Decisions._
  - `repair(body, options) -> Result<(Body, RepairReport), RepairError>`.
    Options turn each kind of repair on and set its limit. All are off by
    default: the caller asks by name.
  - Each entry: what was done, the IDs before and after, and the largest
    distance anything moved.
  - The result passes `validate()` and S3's check, or the call fails and
    returns the report so far and the faults that remain. The input body is
    never changed.
  - This PR has no repair in it: a valid body comes back equal, with an empty
    report.
  - **Decision:** a new body and a list. Rejected: changing the body in place,
    and a report that only counts changes.
  - **Decision:** in `kernel`, since bodies from JSON or from a caller need it.
  - If no crate called `kernel` exists yet, whichever track needs it first
    creates it.
  _Depends on: T2, S3, B4._

- [ ] **R2. Join edges that nearly meet.** _Decisions._
  - Pairs of free edges whose ends and curves are within the caller's limit
    become one edge. A gap `<` the limit joins; a gap equal to it doesn't,
    matching `coincident`.
  - One edge's curve is kept, the other face gets a new p-curve (G4 or S7),
    and the edge's tolerance covers the gap.
  - Two candidates for one edge within the limit: neither is joined, and both
    are reported. Choosing the nearer would be a guess.
  - **T2 bounds the useful limit (Q13).** A gap closed this way becomes an edge
    tolerance, which may be at most 10x the model's. A limit
    above the growth limit is an error that says so. Moving the surfaces instead
    would change the design, so it isn't offered.
  - **Decision:** keep one of the two curves. Rejected: an average, which lies
    on neither surface and loses an exact line or circle.
  - The operator that merges two boundary edges is P5-7. If P5-1 finds that
    booleans don't need it, this task writes it, as a PR of its own.
  - **Oracle:** a box cut into six sheets with one shifted by a known gap; the
    joined body's counts are the box's and its edge tolerance covers the gap.
  _Depends on: R1, B3, G4, S7 for other shapes, and P5-7 if it exists._

- [ ] **R3. Correct flipped faces and loops.**
  - A face whose direction disagrees with its neighbours across shared edges;
    a loop that winds the wrong way for its face; a shell that is inside out.
  - Directions spread from one face across shared edges. If that contradicts
    itself (a Möbius strip), it is reported and nothing is changed.
  - Which way is out, for a closed shell, comes from S9. Too near zero to
    decide: reported, not changed. A sheet has no outside, so the
    majority by count is kept and an even split changes nothing.
  - Moves nothing, so every distance in the report is zero.
  - **Oracle:** flip any set of faces of a box: the result equals the box.
    All 64 sets.
  _Depends on: R1, S1, S8, S9._

- [ ] **R4. Remove tiny edges and slivers.** _Two PRs: edges, then faces._
  - An edge that lies wholly within the tolerance of one of its ends is
    collapsed to a vertex. Measured along the curve, not between its ends: a
    closed circle has coincident ends and is not tiny.
  - A sliver face, whose two long sides are within the tolerance of each other
    all along, is removed and its sides become one edge.
  - `<` the tolerance is removed. At the tolerance it is kept: design.md
    treats that as a real feature.
  - Refused and reported: a removal that would leave a face with no outer
    loop, close up a hole, or change the genus.
  - The merged vertex's or edge's tolerance grows to cover what moved, up to
    T2's limit. A chain of tiny edges can exceed it, so the whole chain is
    judged before any of it is removed.
  - **Oracle:** split a box's edge at a distance just under, at and over the
    tolerance from a corner; only the first is undone.
  _Depends on: R1, T2, and R2's merging operator for slivers._

- [ ] **R5. Split faces at creases.**
  - A spline surface with a sharp bend along a knot line is split there into
    smooth faces, so that later steps may assume a face is smooth.
  - **Shared with phase 4, not written twice.** Finding the crease on a
    surface (where, and how sharp) is P4-5, in `nurbs`.
    Splitting a face of a body along a line of constant `u` or `v` is one
    function in `kernel`. Phase 4's builders split before they make faces and
    may never call it; repair does. The threshold angle and its `<` or `<=`
    are phase 4's, and are used here as they are.
  - The geometry doesn't move: the new edges are exact lines on the surface.
  - First version: a crease line that crosses the face's boundary at
    constant-parameter edges. Others need phase 5's curve crossings and are
    reported until then.
  - **Oracle:** two planar patches joined at a known angle into one spline of
    degree 1: two faces and one new edge; at the threshold angle, just under
    and just over.
  _Depends on: R1, P4-5._

### M. Mass properties (proposed, not agreed)

Volume, area, centre of mass and inertia. Phase 5's tests, S9, and callers all
want them. OpenCascade has them (source to confirm). The owner has not answered
this proposal.

**How it is computed on curved faces.** By the divergence theorem, each is a sum
over faces of an integral over the face's region in `(u, v)`. Green's theorem
turns that into an integral round the loops, with p-curves as they are stored:

- volume: a third of `(P − c) · (S_u × S_v)`, with `c` a point near the body to
  keep cancellation small;
- area: `|S_u × S_v|`;
- centre and inertia: the same with more powers of `P`.

The loop's own direction carries the sign for volume, because an outer loop
winds the other way when the face's sense is false. Area takes the sign out.

**To what error.** Two parts, returned as one number beside each value:
- **Integration.** Gauss points on each smooth piece, halving a piece until two
  rules agree to the caller's tolerance. Planar faces with straight edges are
  exact up to rounding. On others this is an estimate, not a proof. A budget
  that runs out is a typed error.
- **The model itself.** Faces meet only within tolerance. A boundary that is
  off by `t` changes the volume by about `t` times the length of the edges
  times the size of the body. Each edge adds its own.

- [ ] **M1. Volume and area.** _Decisions._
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

- [ ] **M2. Centre of mass and inertia.**
  - Uniform density; inertia as a symmetric matrix about a point the caller
    gives, in world axes, plus the principal axes. Equal principal values leave
    the axes free: say so in the result.
  - **Oracle:** textbook values for a box, cylinder, sphere and torus; the
    parallel-axis rule against a moved body; two halves add up to the whole.
  - **Boundary:** two principal values exactly the error apart.
  _Depends on: M1._

**Where it fits.** M1 goes right after S3, before S9. Both are then ready for
phase 5's first end-to-end test (P5-32). M2 can be any time.

### N. Queries (proposed, not agreed)

Phase 5 builds the parts: the nearest point on a shape (P5-4, P5-62), point in
face (P5-18) and point in solid (P5-27). These tasks are the public API over
them. The owner has not answered this proposal. They sit in `kernel`.

- [ ] **N1. Point in solid.** _Decision._
  - Inside, outside, or on, with the face, edge or vertex it is on. "On" is
    strictly within (`<`) the larger of the caller's tolerance and the
    entity's.
  - P5-27's ray method made public, with cavities and several pieces (V1).
  - **On curved faces:** exact roots for planes and cylinders up to rounding;
    splines to P5-63's tolerance. Beyond the "on" band, the answer doesn't
    depend on small errors.
  - **Decision:** rays. Rejected: the solid angle, which is an integral per
    query. It is the oracle instead.
  - **Oracle:** P5-9's solid angle, and membership from a primitive's own
    equation. **Boundaries:** just under, at and just over the tolerance from a
    face, an edge and a vertex.
  _Depends on: P5-27. V1 for cavities._

- [ ] **N2. Closest point on a body.**
  - The point, the distance, and the entity it is on. Candidates are each
    face's nearest surface points that lie inside the face, each edge's, and
    each vertex. Boxes rule out most.
  - Equal distances, as at a sphere's centre: one answer, chosen by lowest
    stable ID, and a flag that it isn't the only one.
  - **On curved faces:** closed form for plane, cylinder, sphere, cone and torus
    (a torus needs only a circle, then a circle). An ellipse edge and splines
    need iteration. Its start must come from a subdivision that can't miss the
    nearest branch, with an error from the last bracket.
  - **Oracle:** points built by moving a known distance off a face along its
    normal, shorter than its smallest radius; dense sampling never finds a
    nearer point.
  - **Boundary:** a foot exactly on a face's edge.
  _Depends on: P5-4, P5-18. P5-62 for splines._

- [ ] **N3. Distance between two bodies.**
  - The least distance and the two points; zero, with a point, if they meet or
    one is inside the other.
  - Pairs of faces, edges and vertices, pruned by boxes. Planes, lines and
    circles first; each other pair is refused by name until its solver exists.
  - **On curved faces:** a lower bound from boxes and an upper bound from a
    found pair; the answer is returned when the two are within the caller's
    error.
  - **Oracle:** boxes, cylinders and spheres at known distances; moving one body
    by `d` along the line between the points changes the distance by `d`.
  - **Boundary:** bodies just apart by the tolerance, at it, and overlapping.
  _Depends on: N1, N2. Split by kind of pair._

**Where it fits.** N1 and N2 follow P5-27 directly, so later boolean tests can
call them. Until then the tests use P5-9 and P5-10. The features phase may want
N2 for choosing edges and faces. N3 has no user in the plan yet.

---

## 4. File formats

STEP support has been removed and is not on the current roadmap.

---

## 5. Parity with open kernels

For these tracks only; phases 4 and 5 have their own tables. From published
documentation, not from code. A blank means not looked up. OpenCascade: its
[shape healing](https://occt3d.com/dev/doc/overview/html/occt_user_guides__shape_healing.html)
and [boolean](https://occt3d.com/dev/doc/overview/html/specification__boolean_operations.html)
guides.

| Capability | OpenCascade | Others | Our first version | Our target |
|---|---|---|---|---|
| Analytic surfaces | plane, cylinder, cone, sphere, torus | truck lists [plane, sphere, torus](https://docs.rs/truck-geometry/latest/truck_geometry/) | the same five: G5-G7 | the same, with normals at poles reported as undefined |
| Extruded, revolved and offset surfaces | own surface types | | no task yet | offsets: no task yet |
| Open sheets and solids | both | truck has [shells and solids](https://github.com/ricosjp/truck) | B | the same |
| Wires and mixed bodies | compounds of any type | CGAL's Nef polyhedra hold [edges, points and open sets](https://doc.cgal.org/latest/Nef_3/index.html) | none | not planned; needs an owner decision |
| Voids | yes | CGAL yes | V | the same |
| Tolerance per entity | vertices, edges and faces; may grow during an operation | | vertices and edges; growth limited: T | a growth limit stated and enforced, which is stricter |
| Geometric validity check | yes, by its shape analyser | | sampled: S3 | proven bounds, after phase 5 |
| Move a body | yes | | rigid: G2 | mirror and scale (TR-3) |
| Volume, area, centre, inertia | yes (source to confirm) | | M1, M2, with an error | the same |
| Point in solid, closest point, distance | yes (source to confirm) | CGAL: point location | N1, N2 | N3, and splines |
| Repair: join, orient, small edges and faces, split at breaks | yes, all | | R2-R5 | the same four |
| Repair: report of changes | history and status flags per tool | | one list, with distances; nothing unreported: R1 | better, and tested |
| Repair: fill holes, close gaps of any size | some (source to confirm) | | no | deliberate non-goal |
| Exact arithmetic | no (source to confirm) | CGAL: exact numbers; polyhedra only (source to confirm) | exact predicates, `f64` geometry | the same |

Notes:
- Fornjot has [been shut down](https://github.com/hannobraun/fornjot) and its
  repository archived, so it sets no bar here.
- After G, S and V the kernel can hold the same solids and
  sheets as OpenCascade, apart from offset surfaces, wires and mixed bodies.
  Before them it can't hold most mechanical parts: a filleted box needs a
  cylinder and a sphere or a spline.

---

## 6. Note for phase 7

Proposed replacement for plan.md's phase 7 line. Not decomposed.

> - **Phase 7 — tessellation.** B-rep → triangle mesh; then rendering. Then
>   STL and 3MF export of the mesh, one way: no mesh import. Both can be
>   written without a new dependency. STL is a plain list of triangles. 3MF is
>   a ZIP archive of XML parts, and its
>   [core specification](https://github.com/3MFConsortium/spec_core/blob/master/3MF%20Core%20Specification.md)
>   lets parts be stored uncompressed, so it needs a ZIP container, a CRC-32
>   and XML text, all small. Files are larger than compressed ones; add
>   compression only if that matters.

### Moving basic tessellation earlier (TR-7)

A question, not a plan. It would need:
- **A watertight rule:** each edge is sampled once and both faces use those
  points. P-curves must be trusted or checked: S3, or the mesher itself (P7-Q3).
- **Triangles inside a trimmed region of `(u, v)`.** `orient2d` is there. A
  good mesh also needs an exact in-circle test, which `numeric` lacks; a plain
  one can do without.
- **A bound on how far a triangle is from its face,** from second derivatives:
  closed form on analytic surfaces, control points on splines (27, 28).
- **Loops that are known to be wound right** (S8), and markers at poles
  (P4-19) for spheres and cones.
- **A crate and its place in design.md.** Both put tessellation in phase 7.

For planes and cylinders alone, phase-7.md proposes an early stage, P7-1 to
P7-12, with STL. It needs 23a and S2 only, because the mesher checks p-curves
and winding itself (P7-Q3). Splines follow 28. 3MF stays in phase 7. Drawing
the mesh is wgpu.md's, and no phase waits for it.

---

## 7. Review findings addressed

| Finding | Where |
|---|---|
| A phase 4 sheet has nowhere to be stored; same for phase 5's single-face sheets | B1-B4, one answer for both |
| Reversing a face is more than its flag | S1 |
| `validate()` doesn't check curves against surfaces | S3 |
| No tolerance per entity, yet fitted edges need one | T1, T2 |
| No home for sphere, cone, torus, ellipse, transform | G |
| An ellipse or circle as a spline loses the angle as parameter | G3: `Ellipse2` is exact and keeps it |
| Winding skipped on mixed and spline loops | S8, with markers followed |
| Nothing checks that a solid is the right way out | S9 |
| Self-intersecting loops | Not here. The check waits for phase 5's intersection code (agreed) |
| Who fits p-curves | S7 only |

---

## 8. Contradictions found

[design-changes.md](design-changes.md) lists those in design.md and the answers,
and this file agrees with that list. Already there: the growth limit against the
import default, healing and file formats as non-goals, "closed" shells, the
flag on degenerate edges, tori waiting for poles, p-curve fitting left to phase
5, segment intersection in phase 3, and PR #72's flag flip. These are new, or
bear on these tasks:

1. **design.md's Euler formula has no term for boundaries.** Section 3, B,
   gives it. A phrase such as "for open shells" isn't enough.
2. **"Measured" tolerance against a strict check.** phase-5.md section 5 sets an
   edge's tolerance to the largest distance found. S3 and 2.7 are strict, so
   such an edge would fail. The stored value must be above the measured one
   (S7).
3. **plan.md, "Decompose only when the phase before it is done",** against
   adding these tracks now. The owner made this exception for phase 3; the
   tracks need the same.

---

## 9. Questions for the owner

### Under design-changes.md's numbers

The full text is there. This is what the answer changes here.

| Question | This file | Tasks |
|---|---|---|
| **Q1.** Growth limit equals the import default | Agrees: measure the limit from the model's tolerance | T2, R2 |
| **Q2.** Linear tolerance only | Agrees | T1 |
| **Q4.** Analytic face beside a spline face | Agrees: fit the spline side. It needs one fitting task for three tracks: S7, in `fit`, right after 32 | S7 |
| **Q5.** When a side is collapsed | Agrees: strictly within the tolerance | P4-19 |
| **Q6.** Today's two-sided sheets | Agrees: rebuild them one-sided | B7 |
| **Q9.** Separate pieces | Agrees: several shells in one body | V1 |
| **Q10.** Winding, and the right way out | Agrees, after checking the code: both are missing. Both are taken here, so P5-8 is dropped | S8, S9 |
| **Q11.** First cone and torus | Agrees. A tube radius that is only within tolerance of the ring's is refused too, because the normal there counts as undefined | G5, G7 |
| **Q13.** Details of repair | Agrees on all three | R1, R2 |

### Only here

- **TR-1. May a sheet have no free edge?** For example, a closed surface that
  isn't meant as a solid, or an older two-sided sheet. **Recommended: yes.** The
  kind says what is meant.
- **TR-3. Mirror and scale.** **Recommended:** one task after G2, before the
  features phase needs mirrored patterns. A mirror needs S1's loop reversal too.
- **TR-6. Are M and N wanted?** **Recommended:** M1 now, since S9 needs it and
  callers will ask for it first. N1 and N2 when phase 5 has their parts. M2 when
  convenient. N3 later. If M1 is refused, S9 needs its volume integral anyway,
  kept private.
- **TR-7. Basic tessellation and STL earlier than phase 7?** **Recommended:
  yes,** for planes and cylinders, beside phase 4, as its own short track. It
  lets people look at results and print them, and a mesh's volume is another
  check. Its cost is review time taken from phases 4 and 5. Section 6 says what
  it needs.
- **TR-8. Who owns the shared tasks?** **Recommended:** the table in section 1.
  In short: the genus operator is P4-20's, p-curve fitting is S7's, P5-8 is
  dropped, and P5-47 keeps only containment.
- **TR-9. Wires and mixed bodies.** Open kernels have them. **Recommended:**
  leave out. `BodyKind` is non-exhaustive, so they can be added.
