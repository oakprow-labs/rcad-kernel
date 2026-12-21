# Phase 5 — boolean operations (proposed plan section)

> **Stages 0 to 3 are in plan.md since PR #109,** and where the wording differs
> plan.md holds. The later stages are still a draft.
>
> **Draft. Not approved.** For the rest, docs/plan.md and docs/design.md change only when the
> owner approves the text. Task labels (`P5-*`) are provisional, not plan
> numbers. The owner's answers of 2026-12-12 to the phase 4 and 5 design
> questions are treated as settled (section 2). Anything they don't settle is in
> section 11.

Written against `gpullela/dev` at `c8c4d0b`. Phases 1 and 2
are done. In phase 3, tasks 21-25 and 30 are done; 23 is decided, and 23a (the
move to `records`), 26-29 and 31-33 are open.

plan.md says to decompose a phase only once the one before it is done. The owner
asked for this early. Section 9 says what to recheck when phase 4 is finished.

## 1. Goal and scope

**Goal.** `kernel::boolean(a, b, op, options)` for union, intersection and
subtraction, by face-face intersection and reclassification, as design.md says.
It returns a body that passes `validate()` and the geometric validity check, or
a typed error. A wrong body is worse than an error.

**Where it is heading.** The owner's goal is functionality at least comparable
to other kernels, open ones first. So a refusal is a stage. Every typed error
for a case we don't handle names the task that lifts it (section 4), or is
listed as a deliberate non-goal.

**First version** (stages 0-3): solids of planes and cylinders, at any angle,
including shared, coincident and tangent faces. **Later** (stages 4-7): voids,
sheets, several tools, the other analytic surfaces, NURBS.

**Non-goals**, with reasons:
- **Non-manifold results**, such as two boxes joined along one edge. The
  halfedge structure is manifold-only by design. They return
  `NonManifoldResult`. This is below what OpenCascade offers (section 3); moving
  to radial-edge is design.md's separate migration question.
- **A user-chosen algorithm.** design.md excludes it. Tolerance is the only knob.
- **Repairing operands.** Repair is a separate step that the caller asks for.
  `boolean` never repairs or moves an operand to get an answer.
- **Meshes** as operands or as an intermediate form.

## 2. Decisions from the owner's answers

| # | Decision | Rejected |
|---|---|---|
| C1 | An intersection curve is exact where a closed form exists. Otherwise it is a fitted NURBS curve with fitted p-curves. The fit error is stored as the edge's tolerance | Always NURBS, which throws away exact lines, circles and ellipses. A lazy curve that holds both surfaces and refines itself when evaluated, which needs a new kind of record and can fail in every caller |
| C2 | A new crate `intersect`, over `numeric`, `geometry`, `nurbs` and `fit`, knows nothing of bodies. Topology work is in `kernel` | Everything in `kernel`, where intersection could not be tested on bare surfaces |
| C3, C9 | Planes and cylinders first. Tangent, coincident and singular cases come in stages, with typed errors until then | Perturbing an operand, which moves geometry beyond tolerance. Exact implicit predicates for NURBS, a research problem |
| C4 | Results are sewn together along their imprints, using free halfedges, after a short check of the alternative (P5-1) | A builder that bypasses Euler operators |
| C5 | Reversing B for subtraction is **inverting a body**: every face's sense flips and every loop runs the other way. It is S1 | Flipping `same_sense` alone. `validate()` then reports `WrongLoopWinding` |
| C6 | An empty result is a valid empty body. Voids and sheet operands are refused, for now | Guessing |
| C7, A2 | Hand-built cases and our own generators. A geometric validity check on every result | `proptest`. Comparing with other kernels |
| C8 | The 100x guard band is a precondition, tested at its boundary. Q3 asks what it measures | Trying anyway |
| C10 | Whole faces and edges keep their IDs. Pieces get new IDs and record their parent | One piece keeping the parent's ID |
| C11 | Fitting a p-curve at its edge's parameter is one shared task (S7) | Two implementations |
| C12 | Operands are always validated; a bad one is `InvalidOperand` | Trusting the caller, over FFI |
| C13 | Tolerance is stored on vertices and edges. Two vertices are compared at the larger of their tolerances. Growth is limited by a named constant, about 10x, provisional | A limit at the guard band, which leaves no margin |

**C1 applies from the first curved case.** A plane cutting a cylinder of radius
`r` at an angle gives an exact ellipse. With the ellipse's parameter `t`
measured from its major axis, its path on the cylinder is `u = u0 ± t`,
`v = v0 + A cos t`. This is a cosine, not a `Line2`, `Circle2` or `Ellipse2`,
and no rational spline equals it. So `v` is fitted, even for this simplest pair,
and the edge needs a tolerance of its own. (Derived here and checked in `f64`,
to 1e-15.) A cubic with about 80 spans keeps a 100 mm amplitude within 1e-5 mm,
from the cubic Hermite bound `A h^4 / 384`. Only cuts square to the axis or
along it are exact on both faces.

## 3. How this compares with other kernels

Read on 2026-12-12; documentation only, no code. Nothing here was run.
Sources:
- **OpenCascade**, [Boolean Operations specification](https://occt3d.com/dev/doc/overview/html/specification__boolean_operations.html) ("OCC" below).
- **truck**, [truck-shapeops](https://docs.rs/truck-shapeops/latest/truck_shapeops/) and its [`and`](https://docs.rs/truck-shapeops/latest/truck_shapeops/fn.and.html).
- **CGAL**, [3D Nef polyhedra](https://doc.cgal.org/latest/Nef_3/index.html).
- **fornjot**, its [repository](https://github.com/hannobraun/fornjot): archived,
  and its front page mentions no booleans. So it has no column.

| Capability | Open kernels | First version | Target | Closed by |
|---|---|---|---|---|
| Planes and cylinders | OCC: any surface of at least C1 continuity. CGAL Nef: planar only | Yes | Yes | P5-13 to 35 |
| Sphere, cone, torus | OCC: yes | Refused: `UnsupportedSurface` | Yes | P5-56 to 59 |
| NURBS | OCC: yes. truck: shapes that implement its traits; spline coverage (source to confirm) | `UnsupportedSurface` | Yes | P5-60 to 70 |
| Coincident faces | OCC: yes, as "same domain" faces. CGAL Nef: yes, exactly. truck: (source to confirm) | Planes and cylinders | All surface types | P5-38, 39; 59; 70 |
| Tangent faces | OCC: accepted, but listed among the causes of failure | Planes and cylinders | Analytic in full; NURBS where the contact can be decided | P5-41, 42; 59; 69 |
| Near-coincident input | OCC: a caller-set "fuzzy" extra tolerance | `GuardBandViolation`, or merged if within tolerance | A caller-set larger tolerance, with every merge reported | P5-43 |
| Voids | OCC: yes, in and out (details: source to confirm). CGAL Nef: yes | `VoidResult` | Yes | P5-47, 48 |
| Sheets | OCC: solids, shells, faces, wires, edges and vertices, with rules per operation; results with open solids are not guaranteed | `SheetOperand` | Trim a sheet by a solid, split a solid by a sheet. No wires or edges as operands | P5-49, 50 |
| Several operands at once | OCC: any number of objects and tools, and a splitter | Two | One object and any number of tools | P5-52 |
| Intersection curves alone | OCC: a section operation | No | Yes | P5-51 |
| History | OCC: modified, generated and deleted shapes | Yes: kept, split, generated, deleted, by stable ID | The same, also when several steps are chained | P5-29, 52 |
| Merging same-surface faces afterwards | OCC: an optional simplification step | No | An optional step, in the history | P5-53 |
| Non-manifold results | OCC and CGAL Nef: yes | `NonManifoldResult` | Non-goal (section 1) | none |
| Self-crossing operands | OCC: excluded; the caller must not pass them | Not detected | Detected: `InvalidOperand` | P5-54 |
| Failure | OCC: errors stop, warnings don't. truck: `Option`, no reason given | A typed error naming the entities | The same | P5-2 |
| Speed | OCC: gluing modes for input known to coincide; parallel runs (source to confirm) | Not measured | Measured first, then decided | P5-73 |
| Closed-source kernels | Parasolid and ACIS: most of these rows (source to confirm) | | | |

Where we aim to be better: vertex coincidence is exact; a result is checked
before it is returned; and coincidence is always verified, where OCC's gluing
option takes the caller's word for it.

## 4. Errors, and what lifts each one

| Error | When | Lifted by |
|---|---|---|
| `InvalidOperand` | `validate()` or the geometric check fails, a tolerance is over the growth limit, or the operands share a stable ID (Q7). It says which | Stays. The caller may repair first, or copy with new IDs |
| `ModelTooLarge` | Size over tolerance is past the dynamic range (Q3) | Stays |
| `GuardBandViolation` | Features too close for the tolerance (Q3) | Partly P5-43; otherwise stays |
| `SheetOperand` | An operand's kind is sheet | P5-49, 50 |
| `VoidOperand`, `VoidResult` | A cavity going in or coming out | P5-48 |
| `UnsupportedSurface` | Neither plane nor cylinder | P5-59, 68, 71 |
| `CoincidentFaces` | Two faces on one surface overlap | P5-38, 39 (analytic); 59; 70 (NURBS) |
| `EdgeOnFace` | An edge lies in the other body's face | P5-37 |
| `TangentContact` | Two faces touch without crossing | P5-41; 59; 69 |
| `SingularIntersection` | Two branches of an intersection cross | P5-42; 59; 69 |
| `AmbiguousVertices` | Vertices chain within tolerance, non-transitively | Stays |
| `ToleranceExceeded` | A new entity would pass the growth limit | Stays; the limit is provisional (C13) |
| `NonManifoldResult` | Four kept sides meet at an edge, or two fans at a vertex | Non-goal |
| `BudgetExceeded` | A stated step or retry count ran out | Stays. A hang over FFI is worse |

## 5. How it works

1. **Check** the operands and bring copies of both into one working body. For
   subtraction, invert B.
2. **Pair** faces whose boxes, grown by tolerance, overlap.
3. **Hit.** Intersect each edge with the faces of the other body. These points,
   and nothing else, become the new vertices.
4. **Intersect** the surfaces of each face pair. Cut each curve at the vertices
   on it, and keep the arcs whose midpoint is inside both faces.
5. **Split** edges at the new vertices, then faces along the arcs.
6. **Classify** each connected group of faces as inside, outside, or on the
   other body facing the same or the opposite way.
7. **Select**, drop the rest, and sew along the arcs.
8. **Check** the result, or return an error.

**Why edges against faces.** A transversal intersection curve enters or leaves a
face exactly where one of that face's edges crosses the other surface. Computing
each such point once gives all the faces round it the same vertex, by identity.
It also means no 2D curve-curve intersection is needed until coincident faces
(P5-36). The earlier draft clipped curves in (u, v) against each face
separately, where two faces could disagree.

**No marching for planes and cylinders.** On one cylinder, each ruling line
meets the other cylinder where a quadratic is zero. So the general
cylinder-cylinder curve has a formula, and can be sampled as densely as the fit
asks. The earlier draft sent this case to the NURBS tracer, its riskiest part.
(Derived here. Levin's work on quadrics is the likely source to cite: source to
confirm.)

**Exact and tolerant.** design.md asks that every comparison which isn't exact
be listed with its reason. Each task lists its own; P5-72 audits them all.

| Decision | How |
|---|---|
| Do two vertices coincide | Exact, on stored coordinates, at the larger of the two tolerances |
| Which way a straight-sided loop winds; is a (u, v) point inside it | Exact (`orient2d`) |
| Is a point on a surface or a curve | Tolerant: a distance against the tolerance |
| Is a point inside or outside, once it is not "on" | Tolerant. It is asked only farther than the tolerance from the surface, where the sign of an `f64` distance is safe |
| Do two surfaces coincide, touch or cross | Tolerant |
| How kept pieces pair up | Neither. By identity, from the imprint |

An exact sign of a point against a stored plane or cylinder (the earlier task
71) is dropped. After a rotation, the corners of a box face are only roughly on
its plane, so the exact sign of such a point means nothing.

**Tolerances are measured, not added up.** A new edge's tolerance is the largest
distance between its curve and its two surfaces along its p-curves. A new
vertex's is the largest distance to what meets there. Neither is below the
operation's tolerance. A piece of an old edge keeps the old edge's. So a chain
of booleans doesn't grow tolerances unless the geometry is really farther off.
The rejected alternative, adding the operands' tolerances to each new error,
grows without bound along a chain.

**Same input, same output.** Every loop over entities goes by stable ID. Arena
order changes when slots are reused, and hash order changes between runs.

## 6. Checking results without another kernel

The oracles share no code with `intersect` or `kernel`:

- **Boxes on a grid of cells.** An axis-aligned box with whole-number corners is
  a set of unit cells, so a boolean is a set operation on cells. Counting gives
  the exact volume and area, the number of lumps and cavities, the genus, and
  whether the result is non-manifold. Two intervals can be related in 13 ways,
  so two boxes in 13³ = 2197, and all of them can be tested. Every face
  coincidence two boxes can have is in there, with the expected error as well.
  A trial script gave the counts below; the test must work them out again.

  | | Body, one lump | Two lumps | Empty | Non-manifold | Cavity |
  |---|---|---|---|---|---|
  | Union | 1215 | 866 | 0 | 116 | 0 |
  | Intersection | 729 | 0 | 1468 | 0 | 0 |
  | Subtraction | 2084 | 48 | 64 | 0 | 1 |

- **Closed-form volumes.** Box less upright cylinder: `πr²h`. A cylinder cut at
  an angle, clear of its caps: `πr²` times the length along its axis. A wedge cut
  through a diameter of the base: `2r²h/3`. Two parallel cylinders: the circular
  lens times the height. Two equal cylinders crossing at right angles: `16r³/3`.
  Unequal ones: one integral in one variable, computed in the test.
- **Set identities.** `V(A∪B) + V(A∩B) = V(A) + V(B)` and
  `V(A−B) = V(A) − V(A∩B)`. When no faces coincide, surface area obeys the first
  as well, and so does the boundary's Euler characteristic:
  `χ(∂(A∪B)) + χ(∂(A∩B)) = χ(∂A) + χ(∂B)`. The last catches wrong topology with
  no geometry at all. It holds because the cuts are closed curves, with χ = 0.
- **Membership.** Whether a point is in A op B follows from the primitives'
  parameters. It is compared with the result at random points, outside a stated
  band round every face.
- **Motion.** Moving or scaling both operands moves or scales the result.
- **Analytic against NURBS** (later). An analytic shape written exactly as NURBS
  must give the same point set as the analytic pair.

## 7. Tasks

**Stages 0 to 3 are in plan.md too, and plan.md holds where the wording differs.**

Every task is one reviewable change and writes its tests first. Thresholds are
tested exactly at, just under and just over, with the `<` or `<=` stated. Each
**decision** goes into decisions.md with the rejected alternative.

### Prerequisites, owned by other tracks

Labels are those of [tracks.md](tracks.md) (B, T, G, S, V, X, R), of
[phase-4.md](phase-4.md) (P4-*) and of phase 3's plan numbers.

| Needed | Task | Used by |
|---|---|---|
| Free halfedges, with their rules in checks and records | B1, B2 | P5-1, 5, 6 |
| An operator that removes a face and leaves its halfedges free; the Euler-Poincaré formula for open shells | B3, B2 | P5-1 |
| Body kind (solid or sheet) | B4 | P5-19, 49 |
| Tolerance on vertices and edges, in `validate()` and in records | T1 | P5-6, 12 |
| Its transitivity rule, checking with mixed tolerances | T2 | P5-19, 22 |
| `Ellipse`, `Ellipse2` | G3 | P5-3, 4, 12 |
| A rigid transform of a body | G2 | P5-10 |
| Closed-form p-curves | G4 | P5-12 |
| Cone, sphere, torus | G5 to G7 | P5-56 |
| Invert a body | S1 | P5-29 |
| Test builders for box, cylinder and sheet | S2 | P5-1, 6, 9, 10 |
| The geometric validity check | S3 | P5-19, 30 |
| A p-curve fitted at its edge's parameter (C11), for a curve and surface given as traits, returning a bound on the 3D error | S7 | P5-12 |
| Winding of every loop (replaces the former P5-8) | S8 | P5-18, 30 |
| A solid is the right way out, shell by shell | S9 | P5-30 |
| Which shell is outer | V1 | P5-47 |
| Restricting NURBS curves (26), NURBS surfaces and their records (27, 28), fitting to a tolerance (31, 32) | Phase 3 | P5-3, 12, 15 |
| The `kernel` crate | S0 | P5-2 |
| Exact conics to NURBS | P4-1 | P5-60 |
| How a collapsed side is marked | P4-18, P4-19 | P5-58 |
| The genus operator (KFMRH) | P4-20 | P5-1, if counting wins |

### Stage 0: groundwork (first version)

- [ ] **P5-1. Sewing, or building from known counts?** _Decision, time-boxed._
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
- [ ] **P5-2. The contract.** _Decision._ The `intersect` crate, empty; in
  `kernel`, `Operation`, `BooleanOptions` (the tolerance, nothing else),
  `BooleanResult` and `BooleanError` with section 4's variants, each naming the
  entities by stable ID. If Q7 is answered as recommended, operands are taken by
  value and a failed call hands them back inside its error. Rejected: losing the
  caller's model on failure. design.md's crate layout must
  be approved first. S0 creates `kernel`.
  Tests: each variant's message; the default tolerance.
  _Depends on: S0 (the `kernel` crate)._
- [ ] **P5-3. Part of a curve.** A method on `Curve` and `Curve2` giving the same
  curve on a smaller range, with the parameter unchanged: `Line`, `Circle`,
  `Ellipse`, NURBS, and their 2D forms. An edge has one curve and no range of its
  own, so splitting one needs this.
  **Oracle:** equal points at equal parameters, bit for bit where no knot is
  inserted. Boundaries: a range equal to the domain; ends one ulp outside, an
  error; a length of exactly the tolerance, under and over.
  _Depends on: 26, G3 (ellipse)._
- [ ] **P5-4. Nearest point on analytic shapes.** The parameters of the nearest
  point on `Line`, `Circle`, `Ellipse`, `Plane` and `Cylinder`, and the distance.
  An angle comes back in the domain given, whatever turn it is on.
  **Oracle:** points built by moving off the shape along its normal; brute-force
  sampling for the ellipse. Boundaries: a point on an axis or at a centre is a
  typed error; both sides of a seam; the ends of a domain.
  _Depends on: G3 (ellipse)._
- [ ] **P5-5. Split an edge.** _Decision._ A `topology` operator that puts a
  vertex inside an edge, and its inverse. MEV only grows an edge from a corner.
  The caller gives the geometry of both halves; as in PR #14, the operator checks
  structure only. Decision: both halves are new edges with new IDs (C10).
  Rejected: one half keeping the old edge, as the textbook operator does.
  **Oracle:** V and E up by one, the rest unchanged; split then join gives the
  same body, apart from IDs. Tests: a seam; a closed edge; a free edge; running
  out of IDs changes nothing.
  _Depends on: B2 (free halfedges in records and checks)._
- [ ] **P5-6. Two bodies in one.** _Decision._ `topology`: copy a body into
  another, keeping every stable ID; copy with new IDs, returning the map; and give
  an entity a new ID, for a face that MEF split in place. `Body` can't be cloned
  today. Equal IDs in the two bodies are an error (Q7). Rejected: going through
  `BodyRecord`, which fails for a shape with no record and checks the
  transitivity of coincidence before the two bodies are joined.
  **Oracle:** compare records before and after, ID by ID. Tests: colliding IDs of
  the same and of different kinds; a retired ID is never found again.
  _Depends on: B2, T1, S2 (builders)._
- [ ] **P5-6a. Parent records.** _Changes the record format._ Each entity may name
  the entities it came from, by stable ID, even ones that no longer exist (C10,
  Q8, P5-QB). Saved with the body; absent in old files. Nothing in `validate()` reads
  them, except to refuse an entity that names itself.
  **Oracle:** JSON fixtures unchanged, byte for byte, when there are no parents;
  round trip when there are. Tests: none, one and two parents; a removed entity
  takes its record with it.
  _Depends on: P5-6._
- [ ] **P5-7. Sew two free edges.** _If P5-1 chose sewing._ A `topology` operator
  that joins two free halfedges into one edge, merging their end vertices where
  needed, and joining two shells into one or adding a handle. Its inverse cuts an
  edge open. The caller says which vertices and edge survive; nothing is compared
  by position.
  **Oracle:** Euler-Poincaré for open shells after every call; a box sewn from six
  squares; a torus from one square; sew then cut. Tests: halfedges running the
  same way refused; the last of a fan closes it; a join that would pinch a vertex
  refused; seeded random sequences. If P5-1 chose counting, this task is not
  needed, except that R2 then writes the sewing it needs. It never makes the
  genus operator: that is P4-20's.
  _Depends on: P5-1._
- **P5-8 is dropped.** S8 (winding of every loop) and S9 (a solid is the right way out)
  are tracks.md's, and cover what it was to do. The label stays unused, so that the
  others keep their numbers.
- [ ] **P5-9. Measure a body, in test support.** The integral of a function over a
  face: by Green's theorem, around its loops in (u, v). From it come volume, area
  and the solid angle seen from a point, which is 4π inside and 0 outside and so
  tells membership. Uses shape evaluation and nothing from `intersect` or
  `kernel`.
  **Oracle:** box, cylinder, a box with a hole; unchanged by a rigid motion; an
  integer-cornered box gives its volume exactly (`==`).
  _Depends on: S2 (builders)._
- [ ] **P5-10. The cell and membership oracles, in test support.** Section 6's
  box cells, with lumps, cavities, χ and non-manifold detection; "inside" from a
  primitive's parameters and placement; seeded generators of placements.
  **Oracle:** hand-counted cases: touching at a face, an edge and a vertex; a
  cavity; a ring of cells with genus 1.
  _Depends on: S2 (builders), G2 (transform a body)._

### Stage 1: planes and cylinders, as surfaces (`intersect`; first version)

- [ ] **P5-11. Results, and a checker for them.** What intersecting two surfaces
  returns: nothing; curves, each with its p-curves, its error and whether it is
  closed; isolated points; touching curves; crossing points; or the same surface.
  In test support, a checker that samples a result densely: points on both
  surfaces, p-curves on the 3D curve, and no branch missing compared with a sign
  grid. Analytic surfaces only, so it needs nothing from NURBS.
  **Oracle:** the checker rejects results damaged by hand, one per rule.
  _Depends on: P5-2, P5-4._
- [ ] **P5-12. P-curves of an intersection curve.** _Decision._ Closed form where
  one exists: a line or circle on a plane or cylinder, an ellipse on its plane.
  The closed forms are G4's, and this task uses them. Otherwise the shared fit, S7, at the
  curve's parameter, with its error. Rejected: a second copy of the closed forms
  (G4's decision). Also rejected: an exact cosine p-curve type. C1 chose
  fitting, and a type for one pair of surfaces costs a record.
  **Oracle:** `v0 + A cos t` for the ellipse. Boundary: an error at, under and
  over the tolerance asked for.
  _Depends on: P5-11, T1, S7, G3, G4._
- [ ] **P5-13. Plane with plane and with cylinder.** Closed forms: a line; a
  circle; an ellipse; two lines; one touching line; nothing; the same surface. The
  rule for each case is stated as a distance across the faces' extent, not a bare
  angle, so that "parallel" means the gap stays under tolerance where it matters.
  **Oracle:** the checker; plane equations solved by hand. Boundaries: a plane at
  exactly the tolerance from touching, and either side; tilts of 1e-12, 1e-11,
  1e-10 and 1e-5 rad; a very long ellipse, whose box outgrows the faces.
  _Depends on: P5-12._
- [ ] **P5-14. Cylinder with cylinder, closed forms.** Parallel axes: two lines,
  one, or none. One axis: the same surface, or nothing. Equal radii with axes that
  meet: two ellipses, with their two crossing points marked.
  **Oracle:** the checker; the lens's corner angles. Boundaries: centre distance
  against `r1 + r2` and `|r1 − r2|`; radii that differ by the tolerance; axes that
  miss by the tolerance.
  _Depends on: P5-13._
- [ ] **P5-15. Cylinder with cylinder, general.** _Decision._ Section 5's formula,
  sampled and fitted. If every ruling of one cylinder meets the other, the curve
  has two smooth branches in its angle. If not, it is one closed loop with two
  turning points, where the square root has infinite slope. There,
  `angle = middle + half·cos s` makes it smooth in `s`. Swapping the cylinders must
  give the same points. Decision: how closeness between samples is bounded.
  **Oracle:** the checker, whose distance to a cylinder is closed form; the curve
  for axes that meet at right angles. Boundary: a discriminant whose smallest value
  is just above zero, at zero (`SingularIntersection`) and just below.
  _Depends on: P5-12, P5-14, 32._
- [ ] **P5-16. Edge curve with a plane or cylinder.** Lines, circles and ellipses.
  Returns parameters, points, whether each crosses or touches, or "lies in it".
  **Oracle:** roots chosen first, curves built through them. Boundaries: two roots
  merging into one; a root exactly at an end; a line inside the surface to within
  tolerance.
  _Depends on: P5-4, P5-11._
- [ ] **P5-17. Fitted edge curve with a plane or cylinder.** A result of one
  boolean has spline edges, so a second one needs this. Isolate roots with the
  convex hull of each Bézier piece, then refine. A step budget gives
  `BudgetExceeded`.
  **Oracle:** an analytic curve written as NURBS gives P5-16's points; a spline
  with known roots. Boundaries: a root at a knot; a double root; hulls that just
  touch the tolerance band.
  _Depends on: P5-16, 26._
- [ ] **P5-18. Is a point in a face?** In `kernel`: inside, outside, on an edge or
  on a vertex. Exact for straight-sided loops. Tolerant for curved ones, with
  distance to the boundary measured in 3D, since (u, v) has mixed units. Seams and
  holes included.
  **Oracle:** shapes with a closed-form inside; P5-9's integral. Boundaries: the
  tolerance from an edge and from a vertex; a ray through a corner.
  _Depends on: P5-4, S8._

### Stage 2: solids that cross cleanly (`kernel`; first version)

Coincident, tangent and singular cases return their errors here.

- [ ] **P5-19. Preconditions.** Both bodies are solids; pass `validate()` and the
  geometric check at the operation's tolerance; no tolerance over the growth limit;
  no shared IDs; the model's size; and the guard band between each operand's
  vertices (Q3). `numeric` gains "within, or exactly at" beside the strict
  `coincident`, since design.md wants separation of **more than** 100x.
  **Oracle:** distances built from exact sums of squares (3-4-5 triangles).
  Boundaries: exactly 100x is refused (`<=`), one ulp over is accepted; a size of
  exactly 1e11 tolerances is accepted (`<=`), one ulp over is refused.
  _Depends on: P5-2, P5-6, T1, T2, B4, S3 (validity check)._
- [ ] **P5-20. The hard-case corpus, before the algorithm.** Like task 14b: cases
  with their expected answer and, until the pipeline exists, their current one.
  Faces coincident and at 0.5, 1, 2, 10, 100 and 101 tolerances apart; tangent
  cylinders; a corner on an edge; slivers; operands at 1 km; a rotated copy of each.
  **Oracle:** P5-10, or a closed form stated beside the case.
  _Depends on: P5-9, P5-10, P5-19._
- [ ] **P5-21. Which faces can meet.** Face boxes, grown by the tolerances, and the
  pairs that overlap. A face's box comes from its edges and surface, not from the
  surface's whole domain.
  **Oracle:** all pairs, by brute force. Boundary: boxes exactly the tolerance
  apart count as overlapping (`<=`).
  _Depends on: P5-19._
- [ ] **P5-22. New vertices.** _Decision._ Every edge of one body against the faces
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
- [ ] **P5-23. New arcs.** For each face pair: intersect the surfaces, cut each
  curve at P5-22's vertices on it, keep arcs whose midpoint is inside both faces.
  One arc is one object, shared by both bodies. An end with no vertex is an internal
  fault and an error, never dropped.
  **Oracle:** arcs of box pairs listed by hand. Tests: a curve through a hole; whole
  closed curves; a curve that crosses a seam. Boundary: an arc as long as the
  tolerance.
  _Depends on: P5-13, P5-22; P5-14 and P5-15 for pairs of cylinders._
- [ ] **P5-24. Split the edges.** Cut each edge at its new vertices; the pieces
  share the parameter of their p-curves.
  **Oracle:** counts; the geometric check. Tests: several cuts in any order give the
  same body; a cut at an existing vertex does nothing; a seam.
  _Depends on: P5-3, P5-5, P5-22._
- [ ] **P5-25. Split faces along open chains.** Arcs that start and end on a face's
  boundary, added one by one with MEV and MEF. At a vertex with several corners,
  the corner is found from the directions in (u, v): exact for lines, tolerant for
  curves. A tie is `TangentContact`. Both pieces get new IDs.
  **Oracle:** areas of the pieces add up to the face's. Tests: two crossing chains;
  a cylinder cut across, seam to seam, and along; a chain between two loops of one
  face. Boundary: directions exactly the angular tolerance apart.
  _Depends on: P5-6, P5-23, P5-24._
- [ ] **P5-26. Split faces along closed curves, and place the holes.** A curve
  inside a face is made with a temporary edge, a closed MEF and KEMH. A hole goes to
  the piece that contains it, by PR #22's join, split and cut.
  **Oracle:** areas. Tests: a disc in a square; nested curves; a hole on each side of
  a cut; no temporary edge is left.
  _Depends on: P5-18, P5-25._
- [ ] **P5-27. Is a point in a solid?** A ray and the faces it hits: inside, outside,
  or on. A ray that passes within tolerance of an edge, a vertex or a tangent is
  dropped for the next of a fixed list; when the list runs out, `BudgetExceeded`.
  **Oracle:** P5-9's solid angle; membership. Boundaries: a point at the tolerance
  from a face; every ray of the list blocked in turn.
  _Depends on: P5-16, P5-18._
- [ ] **P5-28. Classify and select.** Connected groups of faces, bounded by arcs; one
  well-inside point of each is tested. A second point from each group must agree, or
  it is an error. Then the table: which groups each operation keeps. Only faces are
  classified: the edges and vertices follow from them.
  **Oracle:** membership for every group; the whole table, entry by entry.
  _Depends on: P5-26, P5-27._
- [ ] **P5-29. Assemble, with history.** _Decision._ P5-1's method. Each arc must have
  no kept sides or exactly two, running opposite ways; four is `NonManifoldResult`.
  Empty and several-shell results. Pieces record their parents (P5-6a), and the
  result carries P6-1's account (phase-6.md, section 7), by stable ID: kept, moved,
  piece, merged or made for each entity of the result, and one fate for each operand
  entity. An intersection edge names its two operand faces, not the pieces beside it.
  Decision: the rule that decides which entity is which when two become one (Q8).
  If it is too large, history is a second PR.
  **Oracle:** every entity of the result has exactly one origin, and every operand
  entity one fate. Tests: the same body whatever order the operands were built in.
  _Depends on: P5-6a, P5-7, P5-28, S1 (invert), P6-1 (the account)._
- [ ] **P5-30. The check before returning.** `validate()`; the geometric check (S3);
  and S9's check that each shell is the right way out, shell by shell, by the sign
  of its volume. A ray from outside (P5-27) stays in the tests, as a second
  opinion. Before V1, S9's check calls a negative shell a fault, so this task asks
  S9 for each shell's signed volume first: a negative one in the result of a
  boolean is a cavity, `VoidResult`.
  **Oracle:** bodies damaged by hand, one per rule; the one box pair in 2197 with a
  cavity.
  _Depends on: P5-27, P5-29, S3 (validity check), S8, S9._
- [ ] **P5-32. Boxes, end to end.** Every relation of the 2197 where no faces, edges
  or vertices touch, with all three operations; then rotated boxes.
  **Oracle:** cells; identities of volume, area and χ; membership.
  _Depends on: P5-10, P5-20, P5-30._
- [ ] **P5-33. Box and cylinder.** Blind hole, through hole (genus 1), boss, a cut at
  an angle. The first fitted p-curves in a body.
  **Oracle:** closed-form volumes; genus.
  _Depends on: P5-32._
- [ ] **P5-34. Two cylinders.** Parallel; unequal, crossing; partly piercing.
  **Oracle:** lens; the one-variable integral; identities.
  _Depends on: P5-33._
- [ ] **P5-35. Random pairs, and chains.** Seeded placements; chains of ten booleans,
  in which tolerances stay under the limit or the call fails cleanly;
  `A − (B ∪ C)` against `(A − B) − C`.
  **Oracle:** identities and membership.
  _Depends on: P5-34._

### Stage 3: touching and coincident (first version)

- [ ] **P5-36. Curve with curve.** On a shared plane or cylinder: crossings, touches
  and overlapping stretches of lines, circles, ellipses and fitted edges. First
  needed here. Closed forms and fitted curves may be two PRs.
  **Oracle:** crossings chosen first. Boundaries: touching at the tolerance; an
  overlap as long as the tolerance; end to end.
  _Depends on: P5-17._
- [ ] **P5-37. Edges and vertices on faces.** An edge lying in a face, along an edge,
  or a vertex on either. The arc is then the existing edge, not a new curve.
  **Oracle:** cells. Boundary: an edge at the tolerance from the face at one end.
  _Depends on: P5-32, P5-36._
- [ ] **P5-38. Faces on one plane.** Overlapping faces are split by each other's
  edges. Where they overlap there is one region, facing the same or the opposite
  way, and selection keeps one copy or none. Lifts `CoincidentFaces` for planes.
  **Oracle:** cells. Tests: flush, stacked, partly overlapping, with holes. Boundary:
  offsets of exactly the tolerance.
  _Depends on: P5-37._
- [ ] **P5-39. Faces on one cylinder.** The same, with seams that don't line up.
  **Oracle:** volumes of stacked and turned cylinders. Boundaries: radii and axes off
  by the tolerance.
  _Depends on: P5-38._
- [ ] **P5-40. All 2197 box pairs.** Every relation, all three operations, with the
  expected error where one is due. `A ∪ A = A`, `A − A` empty, using a copy with new
  IDs (Q7).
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

### Stage 4: more kinds of body (later)

Labels P5-44 to 46 are left free, for splits found on the way.

- [ ] **P5-47. A void lies inside its outer shell.** _Decision._ Only containment.
  In `kernel`, not `topology`: it needs P5-27, and `topology` can't depend on
  `kernel`. So `validate()` does not check it; it is a function of its own, which
  every operation that makes a void calls on its result. V1 stores which shell is outer and which
  is a void; S9 checks the sign of each volume. This task checks that a point of
  each void is inside its outer shell and outside every other.
  **Oracle:** hand-built nested boxes, right and wrong. _Depends on: V1, P5-27._
- [ ] **P5-48. Booleans with cavities.** Lifts `VoidOperand` and `VoidResult`. A shell with
  no arcs is placed by one point. **Oracle:** cells, with two and three nested boxes.
  _Depends on: P5-40, P5-47._
- [ ] **P5-49. Trim a sheet by a solid.** The part of a sheet inside, or outside, a solid.
  Lifts part of `SheetOperand`. **Oracle:** areas in closed form.
  _Depends on: P5-40, B1 to B4 (sheets: free halfedges, body kind)._
- [ ] **P5-50. Split a solid by a sheet.** The pieces, as separate bodies. A sheet that
  doesn't cut all the way through is an error. Sheet with sheet stays refused: their
  union is generally non-manifold. **Oracle:** volumes add up. _Depends on: P5-49._
- [ ] **P5-51. Intersection curves as a result.** The arcs alone, joined into chains, for
  drawings and sections. **Oracle:** lengths in closed form. _Depends on: P5-40._
- [ ] **P5-52. Several tools.** One object and a list of tools, applied in order, with the
  histories joined into one. Rejected for now: splitting all operands together, which is
  faster but is a second algorithm to harden. **Oracle:** cells; any order gives the same
  volume. _Depends on: P5-40._
- [ ] **P5-53. Merge faces on one surface.** An operation the caller asks for (P5-QC), with
  history. **Oracle:** cells' count of flat regions; volume unchanged.
  _Depends on: P5-39._
- [ ] **P5-54. Find crossing faces and loops.** The self-intersection check that A2 left until
  the tools exist, as part of checking an operand. Loops and faces may be two PRs.
  **Oracle:** bodies crossed by hand. Boundary: touching at the tolerance.
  _Depends on: P5-36, P5-23._
  After phase 5's first version, but the features phase waits for it
  (phase-features.md): it is part of that phase's start, not optional later work.
- [ ] **P5-55. Breaker pass on stages 1-4**, as plan.md's "Broken on purpose" says.
  _Depends on: P5-43, P5-48, P5-50 to P5-54._

### Stage 5: spheres, cones and tori (later)

- [ ] **P5-56. Closed forms.** Nearest point on each; pairs that give lines, circles and
  ellipses (plane with each, shared axes, sphere with sphere). Split by surface.
  **Oracle:** P5-11's checker, extended. Boundary: every touching case.
  _Depends on: G5, G6, G7 (the surfaces), P5-14._
- [ ] **P5-57. The other pairs.** Plane with torus; quadrics without a closed form. Use
  rulings where there are any, otherwise P5-65's tracer. **Oracle:** the checker.
  _Depends on: P5-56, P5-65._
- [ ] **P5-58. Apexes and poles.** Splitting and imprinting round a collapsed side, as phase
  4 marks it. **Oracle:** cone and sphere cut through the apex and pole.
  _Depends on: P5-56, P4-18, P4-19 (collapsed side)._
- [ ] **P5-59. End to end, with tangent and coincident cases.** One PR per surface.
  **Oracle:** caps, frusta, lenses and the napkin ring in closed form; identities.
  _Depends on: P5-57, P5-58, P5-42._

### Stage 6: NURBS faces (later)

- [ ] **P5-60. Patches.** Bézier pieces of a surface, their hulls, and the pairs that can
  meet. **Oracle:** brute force. Boundary: hulls exactly the tolerance apart overlap (`<=`).
  _Depends on: 28, P4-1 (conics to NURBS, for tests)._
- [ ] **P5-61. Derivative surfaces and normal cones.** Bounds on where a patch's normal can
  point. **Oracle:** dense samples lie inside. _Depends on: P5-60._
- [ ] **P5-62. Nearest point on a NURBS curve and surface.** **Oracle:** exact arcs and sphere
  patches. Tests: far away, on an edge, near a fold, a budget that runs out.
  _Depends on: P5-60._
- [ ] **P5-63. Edge curve with a NURBS surface.** **Oracle:** known roots; P5-16 on the same
  shapes as NURBS. Boundary: double roots. _Depends on: P5-61, P5-62._
- [ ] **P5-64. Starting points.** At least one on every branch, closed loops included; where
  normal cones rule a loop out, say so. **Oracle:** pairs whose branches are known.
  _Depends on: P5-61, P5-63._
- [ ] **P5-65. Trace an open branch.** Step along the crossing direction and correct back onto
  both surfaces, with the step from curvature and a budget. **Oracle:** P5-13 and P5-15's
  curves. Boundary: the angle between the normals at which it stops with `TangentContact`.
  _Depends on: P5-64._
- [ ] **P5-66. Closed and turning branches.** Closing once, not twice; two branches close
  together not confused. **Oracle:** tori and pierced cylinders as NURBS.
  _Depends on: P5-65._
- [ ] **P5-67. Fit the traced curve.** The curve, then its p-curves; their error becomes the
  edge's tolerance. **Oracle:** the checker. _Depends on: P5-66, P5-12._
- [ ] **P5-68. Booleans with NURBS faces.** Box with loft; plane with free-form patch; sweeps.
  One PR per family. **Oracle:** the analytic twin; identities.
  _Depends on: P5-67, P5-42, P4-28, P4-30 (lofted and swept bodies)._
- [ ] **P5-69. NURBS faces that touch.** Isolated touching points, curves of contact, branches
  that cross. What can't be decided within tolerance stays an error, with a measured list.
  **Oracle:** analytic twins of P5-41 and P5-42. _Depends on: P5-68._
- [ ] **P5-70. NURBS faces that coincide.** The same surface, whole or in part, whatever its
  knots; then surfaces equal only within tolerance. **Oracle:** one surface with knots inserted
  or its degree raised. _Depends on: P5-68, P5-36._

### Stage 7: closing (later)

- [ ] **P5-72. Audit of comparisons.** As task 19 did: every comparison in `intersect` and
  `kernel`, exact or tolerant, with its reason. Run it for the first version too, after P5-42.
  _Depends on: P5-42; again after P5-70._
- [ ] **P5-73. Measure speed.** Times against face count, for box arrays, drilled plates and one
  NURBS pair, as an example program. No target until there are numbers. _Depends on: P5-40._

### Waves

Tasks in one wave can run in parallel once their dependencies are merged. The
limit of three open PRs still applies. No bundles: these tasks are dense.

| Wave | Tasks | Needs first |
|---|---|---|
| 1 | P5-1, 2, 3, 4, 9, 10 | B1-B3, G1-G3 (ellipse, transform), S2 (builders), 26 |
| 2 | P5-5, 6, then 6a; P5-7, 11 | wave 1, T1, 28 |
| 3 | P5-12, 16, 18, 19 | S7 (p-curve fit), G4, S8, S3 (validity check), T2, B4 |
| 4 | P5-13, 17, 20, 21, 27, 31 | |
| 5 | P5-14, then 15; P5-22, 24 | 32 |
| 6 | P5-23, then 25, 26, 28, 29, 30 in order | S1 (invert), S9 |
| 7 | P5-32, then 33, 34, 35; P5-36 beside them | Breaker pass on stages 1 and 2 |
| 8 | P5-37, 38, then 39 and 40 together; then 41, 42; P5-43 after 39 | |
| | **First version complete:** P5-72's first run and a breaker pass | |
| 9 | P5-47, 49, 51, 52, 53, 54, 73; then 48, 50, 55 | |
| 10 | P5-56; P5-60, then 61 and 62, 63, 64, 65, 66, 67 | G5-G7 (surfaces), phase 4 |
| 11 | P5-57, 58, then 59; P5-68, then 69 and 70 | |
| 12 | P5-72 | |

Wave 6 is the long one: it is serial because each step edits the body the last
one left. P5-20 runs against the pipeline piece by piece as it appears.

## 8. File formats

STEP support has been removed and is not on the current roadmap.

## 9. Recheck when phase 4 is done

- **Sizes.** Least certain: P5-7, 15, 22, 25, 26, 29, 36, 38, and all of 64-70. Split any
  that pass 30 minutes. P5-44 to 46 are free for that.
- **P5-1's outcome** rewrites P5-7 and P5-29.
- **Whether stages 0-3 must wait for phase 4 at all.** They use only the tracks, phase 3
  and an almost empty `kernel`. plan.md names only phase 2 as a prerequisite. They could run
  beside phase 4, if the owner allows it as for phase 3.
- **Phase 4's** collapsed-side marker (P4-18, P4-19; P5-58), crease splitting (P5-25 assumes
  a face has no crease), conics to NURBS and degree elevation (P5-60, 70), and KFMRH, which
  is P4-20's (P5-1).
- **The tracks:** B3's operator for opening a shell; T2's transitivity rule (P5-22 must use
  the same one); S3's validity check, and how it samples; S7, the one task that fits
  p-curves.
- **Phase 3:** the error bound that task 32 really gives (P5-12, 15), and surface records.
- **Every "gap" claimed here**, against the code: no edge split, no body copy, no nearest
  point, no part of a curve.

## 10. Research and risks

**To open before citing.** None of these were opened, except where section 3
links one. All are (source to confirm), and go in decisions.md only once read:
- surface intersection and tracing: Patrikalakis and Maekawa's book; Barnhill and
  Kersey on marching; Grandine and Klein on finding every branch first; Sederberg and
  Meyers on normal cones and loops (P5-60 to 66);
- quadrics: Levin; Miller and Goldman (P5-15, 56);
- classification and regularised operations: Requicha and Voelcker; Tilove (P5-28);
- tolerances: Jackson on local tolerances; Segal on consistent merging. Read these first:
  P5-22 rests on them;
- how Parasolid and ACIS keep intersection curves (Q8).

Already in design.md: Mäntylä for the operators, Shewchuk for the predicates.

**Risks**
1. **A missed branch makes a wrong body, not an error.** The defences are the
   check in P5-28 that two points of a group agree, the rule in P5-23 that every
   end has a vertex, and the χ identity. For planes and cylinders the branches are
   known. For NURBS (P5-64) this is the largest unknown of the phase.
2. **Geometry and topology disagree within tolerance.** A result can pass every
   check and still fail the next boolean. P5-35's chains look for this.
3. **Vertices that chain.** How often real models hit `AmbiguousVertices` is unknown.
4. **Coincident faces are normal in CAD.** So the first version isn't useful before
   stage 3, and stage 2 alone shouldn't be presented as one.
5. **The final check doesn't see everything.** It doesn't find two faces of a result
   that cross, until P5-54.
6. **Fitted edges add up.** Each boolean cuts the stored spline, not the true curve.
   Section 5 measures the error each time; Q8 is about removing it.
7. **Wide prerequisites.** Four tracks and phase 3 must land first. Wave 1 says what each
   task really needs.

## 11. Questions for the owner

Q1 to Q12 are design-changes.md's questions, under its numbers. It has each in
full; here is what phase 5 adds, and what depends on the answer. This draft
agrees with its recommendations. P5-QA to P5-QC are asked only here.

**Q1. The growth limit equals the import default.** Recommended there: measure the limit
from the tolerance of the model worked on, which for an import is the import's.
- For a boolean, that is `BooleanOptions.tolerance`, which the caller sets to the import's
  when an operand was imported. The limit and the guard band are then 10x and 100x that.
- Rejected: taking the largest tolerance found in the operands. In a chain, each result could
  then raise the limit of the next.
- P5-19 and 22 depend on it.

**Q3. What C8's precondition measures.** Recommended there: two checks, two errors.
- **Size:** the extent of both operands together is at most 1e11 tolerances. Otherwise
  `ModelTooLarge`. Exactly 1e11 is accepted.
- **Guard band:** features that don't coincide are more than 100x the tolerance apart.
  Otherwise `GuardBandViolation`. Exactly 100x is refused. It is checked where the operation
  meets two features, as that file says.
- **One addition:** the vertices within each operand are checked at the start. The grid that
  `validate()` uses makes this cheap, and C8 asks for a precondition on the operands.
- Cost: near misses are refused until P5-43. P5-19 and 22 depend on it.

**Q7. Do operands survive?** PR #12 gives every entity of a model its own ID, and expects
entities to move between bodies and keep it. Under C10 a whole face keeps its ID in the
result, so an operand that lives on would hold the same ID. Recommended there: consume the
operands, and treat a shared ID as `InvalidOperand`.
- **One addition:** a call that fails hands both operands back, unchanged, inside the error.
- `A ∪ A`, or the union of two results that both came from A, shares IDs. The caller copies
  one with new IDs first (P5-6). To get both `A ∪ B` and `A ∩ B`, as the tests do, the
  caller builds or loads the operands again.
- P5-2 and P5-6 depend on it.

**Q8. What merged entities and intersection edges record.** Recommended there: a list of
parents. A merged entity gets a new ID and both parents. An intersection edge has the two
faces it came from as parents. This is also the question whether the curve can be
recomputed more precisely later. It can, with no stored copy of the surfaces: after sewing,
the edge lies between faces on both of them, and its stored curve picks the branch and
starts the refinement.
- **One addition: a mark on the edge,** saying "this edge is where its two faces' surfaces
  meet". The parents are history, and may no longer exist. The mark is about the body as it
  is, and tells a later refinement that the
  curve wasn't designed separately.
- **Cost of the mark:** one field on `Edge` and in its record, absent in old files. Every
  operation that changes the edge's curve, or the surface of either face, must keep or clear
  it. The geometric check gets a rule. It is one small task beside T1, and refining is
  another, later. The parents alone cost only P5-6a.
- **Against the mark:** any edge between two surfaces that cross cleanly can be refined
  without it. If in doubt, take the parents now and leave the mark; old files would then be
  unmarked.
- **Also needed:** vertices follow the same rule as faces and edges. A whole face's loops
  keep their IDs. A shell that nothing touched keeps its ID, and any other is new and records
  the shells it came from.
- P5-6a and P5-29 depend on it.

**Q9. Separate pieces and non-manifold results.** Recommended there: several shells of one
body, and an error. This draft needs both answers for P5-29: cutting a slab in two is an
ordinary operation. Until
V1 and P5-47, every shell of a result is a separate piece, since cavities are refused.

**Q10. What validity must cover first.** Recommended there: the winding of mixed and spline
loops, and a check that a solid is the right way out, both in the shared groundwork
(S8 and S9 in tracks.md, which takes both). If so:
- P5-8 is dropped: S8 owns the winding of every loop and S9 the check that a solid is the
  right way out. P5-18 depends on S8, and P5-30 on S3, S8 and S9;
- S9's check works shell by shell, not on the whole body, and P5-30 uses it so. A body with a
  cavity has a positive volume in total, and only its inner shell is negative;
- P5-9 stays. An oracle can't use the code that it judges.

**Q12. Simulation of Simplicity.** Recommended there: keep it only for ties on planar data,
or drop it. No task here uses it, so phase 5 works with either.

**P5-QA. Is the first version's scope right?** Recommended: stages 0-3. It isn't finished at
stage 2, because flush and stacked faces are what users do first.

**P5-QB. Where is the parent record kept?** Recommended: each entity's direct parents in the
body, saved with it, as design-changes.md words it. The full account, with what was deleted,
is also returned to the caller. Cost: a record-format change (P5-6a), and after several
operations the chain back has gaps unless the caller kept the accounts. Rejected: only
returning it, since a caller who drops it loses what C10 promises.

**P5-QC. Should a union merge neighbouring faces on one surface?** Two flush boxes leave a seam
across each side. Recommended: not by default. The faces kept whole keep their IDs, and the
merge is a separate operation (P5-53). OpenCascade also makes it an option.

## 12. Deviations from design.md to approve

- A new crate, `intersect` (C2).
- An operator that sews, and one that splits an edge, beside Mäntylä's set (C4).
- A shell that is open part-way through an operation (B1 to B4 change the definition).
- "Classify each resulting face/edge/vertex using exact predicates". Only faces are classified,
  and whether a point is on a curved surface is a tolerant decision.
- Simulation of Simplicity isn't used. Ties become "on", a typed error or a later task.
  design.md keeps it for intersection curves.
- "Not implemented until phase 3+". Phase 5 needs the tracks and phase 3 for its first version,
  and phase 4 for NURBS faces.
- The testing strategy gains oracles that share no code.
- Tolerance is "exposed later as a parameter". It is there from P5-2, and P5-43 gives it its
  full meaning.
