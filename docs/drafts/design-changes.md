# Proposed changes to design.md

> **Groups 1 to 3 are in design.md since PR #104,** except 1.11, and where the
> wording differs design.md holds. Group 5 is still a draft.
>
> **Draft, not approved.** Nothing in group 5 is in force. design.md is protected:
> the owner approves the text first, then a PR applies it. Checked against the
> code at c8c4d0b.

**How to read it**

- There are four groups, and each can be approved on its own:
  1. stale fixes: design.md no longer matches the merged code;
  2. the decisions for the tracks and phases 4 and 5;
  3. the functionality goal;
  5. file formats.
- Inside a group, the items follow design.md's order.
- `text` blocks are design.md's current words, exactly. `markdown` blocks are
  the proposed words. An "Insert" names the paragraph it goes after.
- Where a later group changes text that an earlier one also changes, the item
  says which wording wins if both are approved.
- **[[Qn: ...]]** marks a sentence that the answers don't settle. It goes in
  only if question n (at the end) is answered as recommended. Remove the
  brackets, or the sentence.
- Codes such as C13 and B7 are question numbers in design-questions.md, as
  answered in design-answers.md. They are not tracks.md's task labels: the B7
  here is the answer on conic parameters, not tracks.md's B7 (one-sided sheet
  fixtures).
- "Beyond the answers" says which sentences come from the drafts, their
  reviews or the code, and not from an answer.

---

## Group 1: stale fixes

No new decisions. Each item records what the code already does.

### 1.1 Topology representation: `Edge` is decided

```text
- **Edge** — the twin pair; 3D curve geometry attaches here. Whether this is
  a distinct arena type or folded into `HalfEdge.twin` is an explicit task-6
  decision, not a default — it determines where curve geometry lives
```

```markdown
- **Edge** — the twin pair, a distinct arena type holding the 3D curve. Its
  `halfedge` is the one that runs along the curve; the twin runs against it
```

**Why.** Task 6 decided it (PR #8; `Edge` in `topology/src/entities.rs`).

### 1.2 Topology representation: face sense, and what a shell is

```text
- **Face** — its loops plus a reference to its underlying `Surface`
- **Shell** — closed set of faces forming one connected solid boundary
```

```markdown
- **Face** — its loops, a reference to its underlying `Surface`, and
  `same_sense`: whether the surface's normal points out of the solid
- **Shell** — connected set of faces. Every edge has two halfedges and each is
  on a face, so every shell is closed as a structure. An open surface is
  stored as a two-sided sheet, whose two coincident faces have opposite sense;
  nothing in the structure tells it from a solid
```

**Why.** The current line calls every shell a solid boundary, but the kernel
builds two-sided sheets (PR #81). `same_sense` came with task 20. If 2.5 is approved, its
text for the shell replaces this one.

### 1.3 Topology representation: p-curve storage and parameter

Insert at the end of the paragraph "**P-curves are not optional.**", after
"it touches every topology operation."

```markdown
A p-curve is stored on its halfedge and shares its edge curve's parameter: the
same domain, and the same point within tolerance at every `t`. Both halfedges'
p-curves therefore run the way the edge's curve does.
```

**Why.** These rules (PR #8, PR #11; `Curve2`'s documentation) bind phases 4
and 5, and design.md only mentions the shared parameter in passing, under NURBS
storage.

### 1.4 Topology construction: loading is the other way to build a body

```text
corruption. Direct handle manipulation outside these operators is a bug,
not an optimization.

`validate()` is then a defence-in-depth check (Euler formula holds, every
twin is reciprocal, every loop closes, winding is consistent, no dangling
handles), not the primary safety mechanism.
```

```markdown
corruption. Direct handle manipulation outside these operators is a bug,
not an optimization. The one exception is loading: `Body::from_record` links
the entities of a saved or imported body itself, and refuses one that fails
the structural check.

The operators guarantee structure, not geometry. They don't check that curves
meet their vertices, or that p-curves match them.

`validate()` is then a defence-in-depth check, not the primary safety
mechanism. It has two levels:
- `validate_structure()`, for a body part-built with the operators: links,
  twins, closed loops, the Euler formula for each shell, one fan of faces at
  each vertex, finite positions, and transitive coincidence;
- `validate()`, for a finished body: all of that, plus each loop winding the
  right way for its face's sense. Loops it can't judge exactly are skipped and
  documented: loops that mix lines and arcs, spline p-curves, and lone
  vertices.
```

**Why.** "All construction goes through Euler operators" hasn't been true since
PR #34. The two levels are from
PR #73, and the skipped loops from PRs #72 and #73. If 2.6 and 2.7 are also
approved, their text follows this.

### 1.5 Numeric foundations: exact predicates are ours, not `robust`

```text
  with adaptive-precision arithmetic. Phase 1 computes their sign in plain
  `f64`; phase 2 makes it exact with Shewchuk's algorithms, the same technique
  used inside Parasolid/ACIS/OpenCascade. Whether through the `robust` crate
  or our own implementation from the paper is decided in phase 2.
```

```markdown
  with adaptive-precision arithmetic. The implementation is our own, in three
  stages: an `f64` filter with Shewchuk's error bounds, then his expansion
  arithmetic, then exact integers where expansions could overflow or
  underflow. It is exact for every finite input. Rejected: the `robust` crate,
  a dependency that is exact only without overflow or underflow.
```

**Why.** Decided and built (PRs #59 and #62; `numeric/src/orientation.rs`). The
claim about what other kernels use is dropped because no source was recorded.

### 1.6 Geometry layer: there is no `Arc`

```text
Phase 1 implementors: `Line`, `Plane`, `Circle`/`Arc`, `Cylinder`. The
```

```markdown
Phase 1 implementors: `Line`, `Plane`, `Circle`, `Cylinder`. An arc is a
`Circle` with a shorter domain, not a type of its own. The
```

**Why.** PR #4 rejected a separate `Arc`.

### 1.7 Geometry layer: topology does look at some shapes

```text
`Curve` and `Surface` traits, structurally separate from topology so
topology never depends on a concrete curve/surface implementation.
```

```markdown
`Curve` and `Surface` traits, structurally separate from topology, so the
structure and its operators never depend on a concrete curve or surface. Two
things look at which shape it is, through its record: saving, and the winding
check, which is exact for lines and circles only.
```

**Why.** `winding()` in `topology/src/validate.rs` matches on
`Curve2Record::Line2` and `Circle2`.

### 1.8 NURBS: the opening, and clamped ends

Two replacements. First:

```text
Later phase, but the requirements are recorded now because they constrain
the trait design above.
```

```markdown
Phase 3, in progress. Curves and the fitting solver exist; surfaces and the
fits themselves are still to come.
```

Second, in "Storage":

```text
  - Ends are clamped only, and other forms are converted on input; parameters
    never wrap.
```

```markdown
  - Ends are clamped only. `KnotVector::new` refuses any other form
    (`NotClamped`). Converting one needs knot insertion and the control
    points, so it is a separate operation on a curve, not part of
    construction. Parameters never wrap.
  - A knot is at most 2^20 in magnitude, and an interior knot is repeated at
    most `degree` times, so a spline is always continuous.
```

**Why.** Unclamped input is refused today, and conversion is task 26 (PR #84;
`nurbs/src/knots.rs`). The two limits were decided in the same PR and bind
saved data.

### 1.9 NURBS: the undefined-normal rule uses the face's size

```text
  `|S_u|` and `|S_v|` over the face, scaled by tolerance over model size.
```

```markdown
  `|S_u|` and `|S_v|` over the face, scaled by tolerance over the face's own
  size, which the caller supplies. At the threshold the normal is undefined
  (`<=`).
```

**Why.** `normal_is_undefined` and `NormalScale` (PR #64) use a length
characteristic of the face, such as a sphere's radius, not the model's size.

### 1.11 Rendering boundary: which phase

```text
Deferred to phase 3+.
```

```markdown
Deferred to phase 7.
```

**Why.** plan.md puts tessellation in phase 7. If 5.6 is approved, its text
includes this.

### 1.12 Crate layout: what exists, and who depends on whom

Two replacements and one insertion. The first three entries:

```text
- `numeric` — `Tolerance` (per-entity, see Tolerance model), orientation
  predicates and exact coincidence (phase 1: `f64`; phase 2: exact)
- `geometry` — `Curve`/`Surface` traits; `Line`, `Plane`, `Circle`/`Arc`,
  `Cylinder`
- `nurbs` (phase 3) — B-spline/NURBS curves and surfaces, knot machinery;
  over `numeric` and `geometry`
```

```markdown
- `numeric` — `Tolerance`, exact orientation predicates and exact coincidence;
  depends on nothing
- `geometry` — `Curve`, `Curve2` and `Surface` traits; `Line`, `Plane`,
  `Circle`, `Cylinder` and the 2D shapes for p-curves; over `numeric`
- `nurbs` (phase 3) — B-spline/NURBS curves and surfaces, knot machinery;
  over `geometry`
```

`fit`:

```text
- (later) `fit` — point-set interpolation and least-squares approximation
```

```markdown
- `fit` (phase 3) — point-set interpolation and least-squares approximation;
  over `geometry` and `nurbs`
- `shape-checks` — unpublished test support: the checks every curve and
  surface must pass; over `geometry`
```

And where `records` stands. Insert after the paragraph that ends "the JSON
format does not change with the move.":

```markdown
Until task 23a makes this move, the record enums are in `geometry`, and each
shape trait has a `record()` method.
```

**Why.** From each `Cargo.toml`: `nurbs` depends on `geometry` only, and `fit`
exists. `records` and `as_any()` are approved but not merged. Drop the
last insertion if 23a lands first.

### 1.13 Licensing: the choice is made

```text
The kernel is open source under a permissive licence. Apache-2.0 (or
MIT/Apache-2.0 dual, the Rust ecosystem default) is the fit. Apache-2.0 also
carries an explicit patent grant.

If outside contributions ever arrive, a CLA keeps relicensing options open;
without one, the licence is effectively frozen by the contributor set.
```

```markdown
The kernel is open source under Apache-2.0, which carries an explicit patent
grant.

Contributors sign the CLA in CLA.md, which keeps relicensing options open;
without one, the licence is effectively frozen by the contributor set.
```

**Why.** The root `Cargo.toml` says Apache-2.0 and CLA.md exists.

### 1.14 Testing strategy

Two replacements:

```text
- **Invariant-based.** Every Euler operator sequence ends with a
  `validate()` assertion in tests; Euler-Poincaré is checked numerically,
  not just structurally.
```

```markdown
- **Invariant-based.** In tests, every Euler operator sequence ends with a
  `validate_structure()` assertion, and every finished body with `validate()`;
  Euler-Poincaré is checked numerically, not just structurally.
```

```text
- **Known-hard numeric cases.** Near-collinear and near-coplanar inputs are
  tested from phase 1, where they're expected to fail or be imprecise, so
  phase 2's exact predicates have a concrete regression target rather than
  being asserted to work in the abstract.
```

```markdown
- **Known-hard numeric cases.** A corpus of hard inputs is recorded with its
  current answers, wrong ones included, before the algorithm that must get
  them right is written. Phase 1 did this for near-collinear, near-coplanar
  and near-coincident input, and phase 2's exact predicates fixed every case.
```

**Why.** PR #73 split the check, and phase 2 is done.

### 1.15 Open questions (deferred): two are closed

Delete:

```text
- Whether `Edge` is a distinct arena type or folded into `HalfEdge.twin`
  (task 6)
- Where p-curves are stored — on `HalfEdge` directly or in a side table
  keyed by (halfedge, face)
```

**Why.** Both were decided in PR #8, and are now stated by 1.1 and 1.3.

### 1.16 References: two crates that are not used

Two replacements:

```text
  Geometric Predicates* — the technique behind the `robust` crate
- `robust` crate (crates.io) — Rust port of Shewchuk's predicates
- `slotmap` crate (crates.io) — generational-index arena storage
```

```markdown
  Geometric Predicates* — the filter and expansion stages of our predicates
- `robust` crate (crates.io) — Rust port of Shewchuk's predicates. Considered,
  not used (PR #59)
- `slotmap` crate (crates.io) — generational-index arena storage. Considered,
  not used (PR #8)
```

```text
- Edelsbrunner & Mücke, *Simulation of Simplicity* — symbolic perturbation
  for true-degenerate cases
```

```markdown
- Edelsbrunner & Mücke, *Simulation of Simplicity* — symbolic perturbation
  for true-degenerate cases. Nothing uses it yet
```

**Why.** Both crates were rejected in favour of our own code.

### Checked and left alone

- Units, tolerance defaults, the dynamic range, the guard band, derivative
  order 2 and the cap of 16, weights, and knot comparison match the code.
- The fitting claims (a tolerance not met is an error; the bound between data
  points) describe tasks 31 and 32, not merged code, and nothing contradicts
  them.

---

## Group 2: decisions for the tracks and phases 4 and 5

### 2.1 Phasing

```text
- **Phase 4+ — construction operations, booleans, feature tree,
  tessellation/rendering.** Not decomposed yet. Boolean ops depend on
  phase 2; the feature tree can likely start in parallel.
```

```markdown
- **Before phase 4 — prerequisite tracks.** Per-entity tolerance; free
  halfedges and a body kind; the remaining analytic surfaces, with the ellipse
  and rigid moves; and shared groundwork: inverting a body, the geometric
  validity check and test bodies.
- **Phase 4 — construction operations.** Surfaces and bodies built from
  curves: ruled, extruded, revolved, lofted and swept. Needs phase 3 and the
  tracks.
- **Phase 5 — boolean operations.** Needs phase 2 for its exact decisions,
  phase 3 for fitting intersection curves, and the tracks. Its first stage,
  on planes and cylinders, does not need phase 4; spline operands do.
- **Features phase — chamfers, fillets, offsets, shelling and draft.** Changes
  to an existing body. Needs phase 5's intersections, its splitting of edges and
  faces, and its check for faces that cross. Comes before the feature tree, so
  that the tree has real features to replay.
- **Phase 6 — feature tree.**
- **Phase 7 — tessellation and rendering.**
```

**Why.** A2, C9, and "Approved earlier". The current text says booleans depend
only on phase 2, but even a plane cutting a cylinder obliquely needs a fitted
p-curve (2.11).

**The features phase** is the owner's answer to Q15. The wording is that of
[phase-features.md](phase-features.md), section 14.1, which gives the reasons.

### 2.2 Tolerance model: Tier 2

```text
**Tier 2 — local/tolerant precision.** Individual edges and vertices may
carry a *looser* precision than the session value, for geometry imported
from dirty sources. This is how tolerant modeling works in Parasolid and
ACIS. Not implemented in phase 1, but `Tolerance` must be shaped as a
per-entity value from the start, not a global constant, or this cannot be
added later without touching everything.
```

```markdown
**Tier 2 — per-entity tolerance.** A vertex or an edge may carry its own
linear tolerance, looser than the model's. An entity without one uses the
model's. Two things need it: imported geometry, and edges whose curve or
p-curves are fitted, such as intersection edges. This is how tolerant modeling
works in Parasolid and ACIS.

- **Storage.** On the vertex and the edge themselves, and in their records.
  Faces and halfedges carry none. Rejected: a side table, which every
  operation would have to carry along. [[Q2: Only the linear tolerance is per
  entity; angles are always compared at the model's.]]
- **Comparison.** Two entities are compared at the larger of their two
  tolerances, strictly (`<`), like every coincidence. For two vertices this is
  still the exact predicate, given the larger value. Rejected: always using
  the model's tolerance, which calls a fitted or imported edge a gap; and the
  sum of the two, which merges points that neither entity claims.
- **Growth.** An operation may loosen an entity, never silently: the new value
  is stored on it. No entity may be looser than a named multiple of the
  model's tolerance, provisionally 10, with exactly 10 allowed; beyond it the
  operation returns an error. The limit must stay well below the 100x guard
  band, or loosened entities could reach features that were meant to be apart.
  The value is settled by trying it on real imported files.
```

**Why.** C13, C1. Rejecting 100x: the growth limit and the guard band would
then be equal, with no margin between them. See Q1: the import default (1e-4
mm) is already exactly 10 times the kernel's 1e-5.

**Beyond the answers.** Rejecting the sum, and comparing a vertex with an edge
by the same larger-of-two rule (the answer names pairs of vertices).

### 2.3 Validity rules: transitivity with mixed tolerances

```text
  invalid. This is a concrete `validate()` check and a non-obvious one.
```

```markdown
  invalid. This is a concrete `validate()` check and a non-obvious one.
  When vertices carry different tolerances, each pair is judged at the larger
  of its two, and the rule doesn't change: the result must still be
  transitive. So a loose vertex that coincides with two tight ones, which are
  apart from each other, makes the body invalid: it can't say which of the two
  it is. It follows that loosening a vertex can invalidate a body that was
  valid, and an operation that loosens one must check its neighbourhood again.
  Rejected: exempting mixed triples, which would hide exactly the ambiguity
  the rule exists to find.
```

**Why.** C13 asks for this to be stated. It can't reject features that respect
the guard band: they are over 100x apart, and no tolerance exceeds 10x. The
speed-up in `check_coincidence` (PR #91) relies on one tolerance for its cost
bound, so the tolerance track must recheck that argument.

### 2.4 Storage and identity: IDs when an entity is split

Insert after the paragraph that ends "means touching every operation."

```markdown
**Identity through an operation.** When an operation builds a result from
existing bodies, a face or edge that is kept whole keeps its ID. When one is
split, every piece gets a new ID, and the kernel records which entity it came
from. The record is history: it is saved with the body, and may name an entity
that no longer exists. Rejected: letting one piece keep the parent's ID, which
makes the choice of piece part of the model's meaning. [[Q8: An entity can
have more than one parent. An edge merged from two coincident ones records
both, and an intersection edge records the two faces that made it.]]
```

**Why.** C10. Today's `make_edge_face` leaves the old ID on one of the two
pieces, so this rule belongs to the operations above the Euler operators, and
they need a way to apply it. Q7 asks what happens to the operands' own IDs.

### 2.5 Topology representation: free halfedges and body kind

Two replacements. First (this wins over the shell text in 1.2):

```text
- **Shell** — closed set of faces forming one connected solid boundary
```

```markdown
- **Shell** — connected set of faces. It is closed exactly when it has no free
  halfedge
- **Free halfedge** — the side of an edge with no face on it. It marks an open
  boundary. It keeps its origin, its twin and its place in the cycle round the
  opening, but it is on no loop and has no p-curve. Every edge still has two
  halfedges
- **Body kind** — solid or sheet, set when the body is built. It records
  intent, and free halfedges are the fact, so the two check each other: a
  solid with a free halfedge is a fault, and `validate()` names the edge. A
  sheet's faces agree on which side is the front, since a sheet has no outside
```

Second:

```text
Halfedge chosen over radial-edge on the assumption that early phases are
manifold-solid-only. Radial-edge is the migration path if non-manifold
sheet bodies become a requirement; these types should be shaped so that
migration doesn't force a rewrite of everything downstream.
```

```markdown
Halfedge chosen over radial-edge on the assumption that early phases are
manifold only: at most two faces meet at an edge, and the faces round a vertex
form one fan, which may be open at a boundary. That covers solids and sheets.
Radial-edge is the migration path if non-manifold bodies become a
requirement, such as three faces meeting at an edge; these types should be
shaped so that migration doesn't force a rewrite of everything downstream.
```

**Why.** "Approved earlier", from options 1 and 2 of the enhancements entry
"Open boundaries and open meshes". Rejected there: the flag alone, which can't
find a gap; paired faces, which can't store a mesh with a gap; and signed
volume, which needs a tolerance on zero. `OPEN_SHELL`, sheets from
construction and sewing all need this. Q6 covers today's two-sided sheets.

**Beyond the answers.** That free halfedges form a cycle round each opening,
which lets a boundary be walked. The body-kind track owns the representation;
if it chooses another, this text follows it.

### 2.6 Topology construction: openings, more operators, and inverting

Insert after the formula `V - E + F - (L - F) - 2(S - G) = 0`.

```markdown
A shell with open boundaries counts each opening as one more face:

    V - E + F + B - (L - F) - 2(S - G) = 0

where `B` is the number of cycles of free halfedges. For a solid `B` is 0.
```

Insert before the paragraph that begins "`validate()` is then".

```markdown
Some changes are beyond the classic set. They are operators too: they live in
`topology`, they keep the formula, and they succeed whole or leave the body as
it was.

- **Splitting an edge** at a point on it.
- **Sewing** two open boundary edges into one, which can join shells and
  change the genus. The caller says which edges pair up. Sewing doesn't search
  for partners by distance.
- **Making a handle** (Mäntylä's KFMRH), for a hole through a solid.
- **Inverting a body**: every face's sense is flipped and every loop is
  reversed, all at once. Flipping the flag alone is not enough, because the
  winding then contradicts it, and one face can't be reversed on its own,
  because its halfedges would run the same way as its neighbours'. Curves,
  surfaces and p-curves don't change, and inverting twice gives the body back.
  An inverted solid describes the space outside it. It is a step inside an
  operation such as subtraction, not a result.
```

**Why.** A2 item 1, C5 (inverting) and C4 (sewing). Checks of the formula: a
square sheet (V 4, E 4, F 1, L 1, B 1) and an open tube (V 2, E 3, F 1, L 1,
B 2) both give 0. `Body::set_face_sense` already says it doesn't rewind loops;
PR #72's "reversing a face is a flag flip" needs an `Edit:` in decisions.md.

**Depends on a check.** C4 was agreed with a condition: first compare sewing
with building each result shell from known counts with Euler operators. If
that wins, drop the sewing bullet here and the matching words in 2.13.

### 2.7 Topology construction: the geometric validity check

Insert after the paragraph on `validate()`.

```markdown
**Geometric validity** is a further level, for a finished body whose shapes
must also fit together:
- each vertex is at the end of each of its edges' curves;
- each p-curve, mapped through its face's surface, follows its edge's curve at
  the same parameter;
- each p-curve lies in its surface's domain, and has its edge's domain.

Distances are judged strictly (`<`) at the larger tolerance of the entities
compared. The level is separate because it evaluates geometry along every
edge. It samples each smooth piece, so it finds faults and is not a proof. It
doesn't find loops or faces that cross themselves or each other: that needs
intersection, and comes after phase 5 builds it.
```

**Why.** A2 item 4; item 5 (self-intersection) waits. Today nothing checks such gaps, and PR #14 left open where this
check lives. The shared parameter means no closest-point search is needed. Q10
lists what it and `validate()` still miss that booleans will produce.

### 2.8 Numeric foundations: ties in intersections

```text
  ad-hoc epsilons. True coincidence ties (a point exactly on a line, past
  what tolerance resolves) are where Simulation of Simplicity — consistent
  symbolic perturbation — applies; not needed until intersection-curve
  construction, noted so it isn't rediscovered from scratch.
```

```markdown
  ad-hoc epsilons. Tangent, coincident and singular contacts are handled as
  cases of their own, one kind at a time; a kind not handled yet is a typed
  error. Geometry is never perturbed to avoid them: that moves it by more than
  the tolerance, and a face lying on another face is an answer the caller
  needs, not a tie to break. [[Q12: Simulation of Simplicity — consistent
  symbolic perturbation — is kept in reserve for ties in exact predicates on
  planar data. It can't decide contacts between spline surfaces.]]
```

**Why.** C3. Rejected there: perturbing the geometry, and exact implicit
predicates for NURBS, which is a research problem.

### 2.9 Geometry layer: exact intersections, the surfaces to add, rigid moves

```text
converted to NURBS. This is what every major kernel does: analytic-analytic
intersections have closed-form exact solutions (plane ∩ cylinder = an
ellipse, exactly), while NURBS ∩ NURBS requires iterative numerical
marching. Converting a plane into a NURBS patch discards exactness for
nothing.
```

```markdown
converted to NURBS. This is what every major kernel does: many
analytic-analytic intersections have closed-form curves (plane ∩ cylinder is
a circle, an ellipse or lines, exactly), while NURBS ∩ NURBS requires
iterative numerical marching. Converting a plane into a NURBS patch discards
exactness for nothing.

`Sphere`, `Cone` and `Torus` join `Plane` and `Cylinder` before phase 4, with
`Ellipse` and its 2D form for p-curves. They follow the rules `Circle` and
`Cylinder` set: angles in radians, finite domains of at most one turn,
parameters that never wrap, an explicit seam, and a normal that points away
from the axis or centre line unless the face's sense reverses it. An ellipse's
parameter is its angle, not its arc length. [[Q11: A cone stops at its apex
and never covers both sides of it. A torus's tube radius is strictly less than
its ring radius, so it doesn't touch itself.]]

**Rigid moves.** A body can be moved by a rotation and a translation. Every
shape keeps its type and its parameter, so p-curves don't change. Mirroring
and scaling are not rigid moves: a mirror also reverses every loop, and
scaling changes what the tolerance means.
```

**Why.** "Approved earlier", C9, and C1's closed forms. "Analytic-analytic
intersections have closed-form exact solutions" is too strong: two cylinders in
general position meet in a curve no type here can hold. A torus needs no
collapsed boundary; a sphere or cone face that reaches its pole or apex does
(2.10).

**Beyond the answers.** The parameter rules, carried over from PRs #3 and #4,
and the limits on rigid moves.

### 2.10 Geometry layer: collapsed boundaries

```text
Degenerate edges carry an explicit flag rather than being discovered by
numerical accident. How a collapsed boundary is represented in topology is
still open (drafts/phase-3.md, Q2) and is decided before phase 4 needs it. When
the normal there counts as undefined is phase 3's shared rule, below.
```

```markdown
They are marked explicitly rather than being discovered by numerical accident.
A collapsed side is a **marker on a loop corner**: at the vertex the side has
shrunk to, the corner holds the p-curve along that side. It is not an edge. It
has no twin and no 3D curve, and the Euler count doesn't see it.

- Anything that follows a loop through (u, v), such as the winding check, goes
  along the marker's p-curve.
- Anything that follows edges, twins or fans of faces passes it by.

[[Q5: A side is collapsed when all of it is strictly closer to one vertex than
the linear tolerance. A longer side is an ordinary edge, and an operation that
would build one shorter than the guard band returns an error.]] When the normal
there counts as undefined is phase 3's shared rule, below.

Rejected: a flagged edge with a zero-area face, a false face every algorithm
must skip; and a flagged edge without a twin, which breaks the rule that every
edge has two halfedges.
```

**Why.** B1. The counts hold: a cone (V 2, E 2, F 2) and a sphere (V 2, E 1,
F 1) both give 0. design-questions.md says the winding check must "learn to
skip" markers, but it has to include them. A full sphere's loop has only the
two sides of its seam, so without the marker its corners enclose no area and
it would be reported as `DegenerateLoop`.

**Timing.** The design says this is decided "before phase 4". Bodies with a
pole or an apex need it too, so it comes before any sphere or cone body.

### 2.11 NURBS: choices for phases 4 and 5

Insert at the end of "NURBS and free-form surfaces".

```markdown
Choices for phase 4:

- **Exact where the type exists.** Extruding a line gives a `Plane`, and a
  circle along its own axis a `Cylinder`. Revolving a line parallel to the
  axis gives a `Cylinder`, and one perpendicular to it a `Plane`. The rule is
  the type, not this list: once `Cone`, `Sphere` and `Torus` exist, a
  revolution that makes one returns it. Everything else is NURBS, and exact
  where a rational surface can be. Rejected: always NURBS, with the analytic
  shape recognised later. That is guessing within a tolerance what was known
  exactly, and it would take the closed-form cases away from booleans.
- **The parameter of an exact conic.** A circle or ellipse written as a NURBS
  has the same points but not the same parameter: it is rational, not the
  angle. A p-curve shares its edge's parameter, so an edge's curve and its
  p-curves are converted together or not at all. [[Q4: An edge between an
  analytic face and a spline one keeps the analytic curve and its angle. Its
  p-curve on the spline face is fitted, and the error is the edge's
  tolerance.]]
- **Lofts are exact at their sections.** A loft passes through every section.
  If that needs a weight that isn't positive, it is an error, not a clamp.
- **The caller pairs the sections up.** Each section has the same number of
  segments, or the loft is refused by name. The kernel makes degrees and knots
  compatible, and lines up the start of closed sections for least twist.
  Compatibility builds new curves, and the loft's edges and p-curves come from
  the surface, so no stored p-curve loses its parameter. Rejected: guessing
  which segments correspond, as the only way to loft.
- **A sharp section.** A section can be marked sharp. The loft is split there,
  with the section as an edge. Otherwise it is smooth across it.
- **Sweeps are approximations.** A swept surface in general isn't a NURBS. It
  meets the caller's `FitTolerance`, or the sweep is an error, not a flag. The
  stored surface, not the ideal one, is what its edges and caps are taken
  from, so the body itself has no gaps.
- **Sweep frames.** The default is rotation-minimising, by double reflection,
  at sample points fixed by the input so that results repeat. Extrusion uses a
  fixed direction. Frenet frames are available, and are not the default
  because they flip or are undefined at inflections.
- **Faces are split at creases.** No face the kernel builds has a crease
  inside it, so later operations can assume that each face is smooth. Two
  one-sided tangents that differ by less than the angular tolerance (`<`) are
  tangent. At or above it the join is a crease, unless the caller gives a
  larger angle.

Choice for phase 5:

- **Intersection curves.** A line, circle or ellipse where the intersection
  has that closed form; otherwise a fitted NURBS. P-curves are exact where the
  surface's parameters allow it, otherwise fitted to the edge's parameter. The
  bound on the fitting error, measured against both surfaces, is stored as the
  edge's tolerance. Even a plane cutting a cylinder obliquely needs this: the
  curve is an exact ellipse, but its path in the cylinder's (angle, height) is
  a sine curve, which no p-curve type holds. Rejected: always fitting, which
  discards exactness; and a curve that keeps both surfaces and recomputes
  itself at every evaluation, which brings its failures into every caller.
```

**Why.** A1, B2, B4 to B8, C1. `Tolerance::is_parallel` can't be used for
creases: it accepts opposite directions, so it would call a full reversal
smooth. "Along its own axis" is needed because a circle extruded obliquely is
an elliptical cylinder.

**Beyond the answers.** The weight error, and taking edges and caps from the
stored surface; both are from the phase 4 draft and its review.

### 2.13 Boolean operations

Three changes. First, how pieces are classified:

```text
pairs, split faces along them, classify each resulting face/edge/vertex as
in/out/on the other solid using exact predicates, keep what the requested
operation calls for.
```

```markdown
pairs, split faces along them, classify each resulting piece as inside,
outside, or on the other solid's boundary facing the same or the opposite
way, and keep what the requested operation calls for.

**Exact and tolerant.** Orientation and vertex coincidence are exact, on the
stored coordinates, as in phase 2. Whether a point lies on a surface, how
closely a curve follows two surfaces, and whether a piece lies on the other
boundary are tolerant. An exact sign there would only report the rounding of
the stored coordinates. Every tolerant comparison is listed in decisions.md
with its reason.
```

Second, what "exposed later" means:

```text
**tolerance** (how aggressively near-coincident geometry merges), exposed
later as a parameter.
```

```markdown
**tolerance** (how aggressively near-coincident geometry merges), exposed as a
parameter of the operation.
```

Third:

```text
Not implemented until phase 3+; recorded now so phase 1/2 types don't
foreclose it.
```

```markdown
**Scope.** Union, intersection and subtraction of two solid bodies. The result
is a body that passes `validate()` and the geometric validity check, or a typed
error. Never a best effort: a wrong body is worse than an error.

**Operands are checked.** The kernel is called over FFI and can't trust its
caller, so both operands are validated in full, and a bad one is
`InvalidOperand`. An option to skip this can come later, if profiling shows
that it matters. [[Q3: Two limits are checked as well, each with its own
error. An operand's extent may be at most the dynamic range (1e11) times the
tolerance. Features the operation finds close together without being
coincident must be more than 100x the tolerance apart, and exactly 100x is
refused.]]

**Assembly.** Splitting a face leaves pieces with open boundaries. The result
is sewn together from the pieces that are kept, along the edges where they
were cut. Which edges pair up is known from the cut, not found again by
distance. Subtraction uses the second body inverted.

**Identity.** Pieces follow the rule in Storage and identity: whole entities
keep their IDs, and pieces get new ones with their parent recorded.

**Stages.** Surfaces and contacts are added one kind at a time. Until a kind is
supported it is a typed error that names the faces, so that a caller sees a
refusal and not a wrong result.

1. Planes and cylinders, with coincident and tangent contacts between them.
2. Spheres, cones and tori.
3. NURBS faces, from lofts and sweeps: first where the surfaces cross
   cleanly, then tangent and coincident ones.

The first version also refuses results with a void, until nested shells are
modelled, and sheet operands, until booleans on sheets are designed. These are
stages too, not limits of the approach. An empty result is valid, and is a
body with no shells. [[Q9: A result in separate pieces is one body with
several shells. A result that would be non-manifold, such as two blocks that
share only an edge, is an error for as long as the kernel is manifold only.]]
```

**Why.** C3 to C6, C8 to C10, C12. `validate()` already accepts a body with no
shells, since every check is over what exists. On the sheet stage: C6 refuses sheets "until the body kind
exists", but that only makes them recognisable. What a boolean on a sheet means
still has to be designed.

**Beyond the answers.** The exact/tolerant paragraph (from the phase 5 review)
and the order of stages 2 and 3.

### 2.14 Crate layout

Two replacements. First:

```text
- (later) `kernel` — geometry + topology together, boolean ops, loft/sweep,
  feature tree
```

```markdown
- (phase 4) `construct` — surfaces from curves: ruled, extruded, revolved,
  lofted, swept; over `numeric`, `geometry`, `nurbs` and `fit`
- (phase 5) `intersect` — intersections of curves and surfaces; over
  `numeric`, `geometry`, `nurbs` and `fit`
- (phase 4) `kernel` — operations that build bodies: construction, booleans,
  and later the feature tree; over `construct`, `intersect` and `topology`
```

Insert after the list:

```markdown
**Order.** Each crate depends only on those before it: `numeric`, `geometry`,
`nurbs`, then `records` and `fit`, then `topology` (over `records`),
`construct` and `intersect` (over `fit`), then `kernel`. `construct` and
`intersect` know nothing of bodies or of each other, so both can be tested on
bare curves and surfaces.

Operations on one spline, such as degree elevation, knot removal and reversal,
belong in `nurbs`. Fitting a p-curve at its edge's parameter belongs in `fit`.
Test bodies (box, cylinder, sheet, and placing them) are in an unpublished
test-support crate, like `shape-checks`, and are not a second modelling API.

Rejected: everything in `kernel`, which mixes surface mathematics with body
building and makes neither testable alone; and skinning in `nurbs`, which would
need `fit`, which is over `nurbs`.
```

**Why.** B3, C2, C11, A2 item 2; explicitly confirmed. `kernel` starts in
phase 4 and depends on `intersect` only from phase 5.

### 2.15 Testing strategy

Insert at the end of the section.

```markdown
- **Every result is checked for validity first.** Any body built by a
  construction or a boolean must pass `validate()` and the geometric validity
  check before a test asks whether it is the right body.
- **Independent oracles.** Expected answers come from code that shares nothing
  with the implementation: closed-form points and volumes, volume identities
  between union, intersection and difference, and membership of sample points
  worked out from the operands' own parameters. Other kernels are not used as
  an oracle, so that nothing is copied and every result can be reproduced from
  the repository.
- **Corpus before algorithm.** Booleans and lofts get a corpus of hand-built
  hard cases and seeded generated families, recorded before the algorithm is
  written.
- **Both sides of every limit.** Each threshold is tested at the value, just
  under and just over, with `<` or `<=` stated.
- **Exact conics** are compared with analytic ones as sets of points, or
  through the map between angle and rational parameter, never at equal
  parameters.
```

**Why.** C7, C8, B7. `proptest` is already rejected by the bullet above it.

### 2.16 Open questions (deferred)

```text
- Whether `Sphere`, `Cone`, `Torus` land before or after NURBS
- Tolerance customization surface for boolean ops
```

```markdown
- The final growth limit for entity tolerances (provisionally 10x), settled on
  real imported files
- Voids, and booleans on sheet bodies (see Boolean operations)
- The check for loops and faces that cross themselves, once intersection
  exists
```

**Why.** The surfaces get their own track, and tolerance is a parameter of the
boolean. The other three are left open by C13, C6 and A2 item 5.

---

## Group 3: functionality goal

### 3.1 Scope

Insert after "feature-history preservation, then performance."

```markdown
**Goal.** The kernel should do at least what comparable kernels do, the open
ones first (OpenCascade is the main measure), and do it better where it can.
This doesn't change the priorities: correctness still comes first, so a case
the kernel can't yet get right is refused with a typed error. Such an error is
a stage, not the end state. Each one either names the task in plan.md that will
remove it, or is listed under Non-goals with the reason.
```

**Why.** The owner's functionality goal, 2026-12-12. If group 3 is approved, the
phase 4 and 5 plans carry a parity table: capability, what open kernels offer,
our first version, our target, and the task that closes the gap.

### 3.2 NURBS: pairing loft sections

Insert in 2.11, at the end of the bullet "**The caller pairs the sections
up.**" Needs 2.11.

```markdown
  This is the strict core, not all there is. Two helpers sit in front of it:
  one splits sections at matching points the caller gives, and one proposes
  matching points. A proposal is returned for the caller to inspect or change,
  and is never applied silently.
```

**Why.** B5 as extended by the goal. A strict loft would otherwise refuse
sections that other kernels accept.

### 3.3 Testing strategy: real models

Insert after 2.15, or at the end of the section.

```markdown
- **Real models.** Models from other systems join the corpus once the kernel
  covers enough surfaces. Each file's licence is checked before it enters the
  repository.
```

**Why.** The goal is measured on real parts, not only on generated ones.

### 3.4 First-version limits are stages

These are worded as stages in their own items, so nothing more is needed if
group 2 is approved:

| First version | Where it says it is a stage |
|---|---|
| Boolean surfaces, tangent and coincident contacts, voids, sheets | 2.13, "Stages" |
| Loft sections must have equal segment counts | 3.2, the helpers |
| Extrude and revolve give NURBS where no analytic type exists | 2.11, "the rule is the type" |
| Growth limit of 10x | 2.2, provisional |
| Self-intersection not checked | 2.7, comes after phase 5 |

Non-manifold results are different. They are refused for as long as the kernel
is manifold only, which is a structural choice: see Q14.

---

## Group 5: file formats

Decided by the owner: STL and 3MF are written. The wording is not yet approved.

### 5.1 Non-goals

```text
- File formats other than the debug JSON. No IGES, and no mesh formats on
  import
```

```markdown
- File formats beyond these: STL and 3MF, written only, from tessellation; and
  the debug JSON. No IGES, and no mesh formats on import
```

**Why.** The owner's decisions. IGES and mesh import stay non-goals, as they
are today.

### 5.3 Phasing: phase 7

Replaces the phase 7 bullet of 2.1. If 2.1 is not approved, 5.6 alone is enough.

```markdown
- **Phase 7 — tessellation**, with STL and 3MF export. Its first stage, planes
  and cylinders with STL, runs beside phase 4.
```

The second sentence waits for P7-Q1. Drawing the mesh is 5.6's render layer, not
part of a phase.

### 5.6 Rendering boundary

```text
The kernel exposes tessellation output (triangle meshes) only. No `wgpu`
types or GPU-specific data appear in `numeric`, `geometry`, or `topology`.
Deferred to phase 3+.
```

The second paragraph, "When picked up: WebGPU ... for a first version", goes too.

```markdown
The kernel exposes tessellation output (triangle meshes) only. No `wgpu`
types or GPU-specific data appear in any kernel crate, `tessellate` included.
Planes and cylinders come first, beside phase 4; the rest is phase 7.

**Meshes.** Each edge is divided once and both its faces use those points, so a
mesh is closed by construction. A mesh that isn't closed is never returned: a face
that can't be meshed is an error for the body. Each triangle, edge line and point
carries the stable ID of what it came from. Positions are `f64`.

**Method.** Tessellation runs on the CPU, in `f64`, and is adaptive: denser where a
surface curves more. The same mesh is drawn, picked from and written to files.
Rejected for now: evaluating patches in compute shaders, the only form of GPU
tessellation WebGPU allows. It works in `f32`, can't share edge points exactly with
a mesh made on the CPU, and can't feed file export. It may return as a display-only
refinement if CPU tessellation proves too slow.

**Mesh files.** The same meshes can be written as STL and 3MF, for printing and
for tools that read nothing else. They are one-way outputs: a mesh is never read back as a body. Density follows the tessellation
tolerance (Tier 3), never the modeling tolerance. The writers are our own code,
and sit above `tessellate`, so tessellation knows
nothing of file formats.

**The render layer.** `render` draws those meshes with `wgpu`. It is optional,
sits above `tessellate`, and has its own Cargo workspace in this repository, so
building or testing the kernel never builds `wgpu`. It reads meshes, never
bodies. The host application owns the window, the device and the camera's
controls. Entities are reported by stable ID. Vertices are `f32` offsets from an
`f64` origin for each body, so a body's distance from the world origin costs no
precision. Rejected: `wgpu` as a feature of `tessellate`, and a member of the
kernel's workspace, because both make every kernel build pay for it.
```

**Why.** "Mesh files" is the owner's decision. The other paragraphs are proposals,
and each can be left out alone:

- **Meshes** and "Planes and cylinders come first": P7-Q1 and P7-Q3.
- **Method:** W-Q4, which is the same question as P7-Q6.
- **The render layer:** W-Q1 and W-Q2. It also needs wgpu.md's change to Non-goals.

Wins over 1.11. Where the writers live, and writing them ourselves, are beyond the
owner's answers. A 3MF file is a zip
package (source to confirm), so its writer is the larger of the two.

---

## Questions for the owner

Each gives the recommendation first. The first four change wording above that
other tracks build on.

**Q1. The growth limit equals the import default.** The kernel's tolerance is
1e-5 mm and import's is 1e-4 mm, exactly 10 times. So an imported body starts at
the limit, and any operation that must loosen it at all fails. A caller who
imports at a looser value is over it from the start.
- **Recommended:** the limit is measured from the tolerance of the model being
  worked on, and an imported body's model tolerance is the one it was imported
  at. It then has room up to 1e-3 mm. The guard band moves with it, to 1e-2 mm.
- Alternatives: a larger limit (it must stay well under 100), or exempting
  imports, which leaves no bound where one is needed most.

**Q2. Is only the linear tolerance per entity?** **Recommended: yes.** Nothing
planned loosens an angle, and `Tolerance` holds both values, so storing a whole
`Tolerance` would invite comparing angles at an undefined one.

**Q3. What does "model size breaks the 100x guard band" (C8) mean?** It joins
two different rules. Model size is limited by the dynamic range, 1e11 times the
tolerance. The guard band is about two features being too close.
- **Recommended:** check both, with separate errors, as worded in 2.13. The
  size check is made at the start. The guard band is checked where the
  operation meets two features, since comparing every pair first is costly.

**Q4. Edges shared by an analytic and a spline face.** A1 and B7 together make
these. Revolve a profile with a line parallel to the axis next to a spline: the
line gives a `Cylinder`, the spline a NURBS surface, and they share a circular
edge. On the cylinder, the p-curve needs the angle as its parameter. On the
NURBS surface, the angle isn't rational, so no exact p-curve exists.
- **Recommended:** keep the analytic circle, and fit the p-curve on the spline
  side. The fit can be far inside the model's tolerance. Phase 4 then needs the
  shared p-curve fitting operation (C11) and per-entity tolerance.
- Alternative: make the whole revolution NURBS when any part is. It is exact,
  but it gives up A1 for mixed profiles.

**Q5. When does a side count as collapsed?** **Recommended:** when all of it is
strictly within the linear tolerance of one vertex. A side between 1x and 100x
is refused by construction as too short to be meant. Alternative: accept it as
a short real edge, which later operations will struggle with.

**Q6. What happens to today's two-sided sheets?** Examples and golden files
use them. **Recommended:** open surfaces become sheet
bodies with free halfedges. The fixtures are rebuilt. A two-sided sheet stays a legal intermediate state of the Euler
operators, but isn't how a finished sheet is stored.

**Q7. Do operands survive a boolean?** If whole faces keep their IDs in the
result and the operand still exists, two live entities have one ID, which PR #12
rules out.
- **Recommended:** the operation consumes its operands, and a caller who wants
  one keeps a saved copy, as an earlier state of the same entities. If the two
  operands share an ID, because they came from separate models, that is
  `InvalidOperand`.
- Alternative: operands survive and every entity gets a new ID with a parent
  record, which contradicts C10.

**Q8. What do merged and intersection entities record?** C10 covers splits
only. **Recommended:** a list of parents. Coincident edges or faces merged from
both bodies get a new ID and both parents. An intersection edge records the two
faces it came from, for naming in phase 6. This also answers the question of
refining an intersection edge later: the two surfaces it must follow are those
of the faces on either side of it, so refinement needs no stored copy of them.

**Q9. Separate pieces and non-manifold results.** **Recommended:** separate
pieces are several shells of one body, and non-manifold results are an error
(phase 5 draft, Q9). One cost: with voids still to come, a body must be able to say whether a second shell is
a separate piece or a cavity.

**Q10. What must validity cover before booleans rely on it?** Two gaps fall
exactly on boolean results. `validate()` skips the winding of loops that mix
lines and arcs, and of spline p-curves. And nothing checks that a solid is the
right way out. **Recommended:** add both to the shared groundwork: a winding
check for mixed loops, then for spline loops, and a check on the sign of the
volume. Without them, "passes validity" says less than 2.13 suggests.

**Q11. Limits of the first cone and torus.** **Recommended:** a cone that stops
at its apex, and only tori whose tube radius is strictly less than the ring
radius. Self-touching tori would come later if files need them.

**Q12. Narrow Simulation of Simplicity?** design.md gives it every coincidence
tie in intersection construction. **Recommended:** keep it only for ties in
exact predicates on planar data, or drop it until something needs it. C3 rejects
perturbing geometry but doesn't name this method.

**Q14. Non-goals and choices that conflict with the functionality goal.** None
is changed above, apart from healing and formats, which you have answered.

| design.md today | What OpenCascade documents | Recommendation |
|---|---|---|
| No direct modeling | Removing features from a shape ([Modeling Algorithms][algos] links to it; source to confirm) | Keep for now, and revisit after phase 5: it is mostly built from boolean parts |
| No IGES | Reads and writes it | Keep. It is an old format |
| No mesh import or mesh modeling, no mesh repair | STL reading (source to confirm) | Keep. This is an exact kernel |
| No sketcher or constraint solver | None found in the guides read (source to confirm) | Keep. It belongs above the kernel |
| No UI or app shell | Ships visualization (source to confirm) | Keep |
| Manifold only (a structural choice, not in the list) | Booleans take compounds, shells, faces, wires and edges as well as solids ([Boolean specification][bool]), and sewing has a non-manifold mode ([Modeling Algorithms][algos]) | Keep for phase 5. Sheet operands are a stage. Non-manifold bodies need radial-edge, so decide after phase 5 whether to list them as a non-goal |

[algos]: https://occt3d.com/dev/doc/overview/html/occt_user_guides__modeling_algos.html
[bool]: https://occt3d.com/dev/doc/overview/html/specification__boolean_operations.html

**Q15. Fillets, chamfers, offsets, shelling and draft. Answered by the owner
(2026-12-12): agreed, a features phase.** The place in the order and the order
of the operations are the lead's proposals, in [phase-features.md](phase-features.md).
OpenCascade documents all five ([Modeling Algorithms][algos]). design.md and plan.md mention none of
them, neither as a phase nor as a non-goal. **Recommended:** name a phase for
them after booleans, which they depend on, and leave its design until then.
Without it, the goal in 3.1 is not met for ordinary mechanical parts.

---

## Contradictions found

In the answers and questions:
- The 10x growth limit equals import's default (Q1).
- C8 joins two rules (Q3).
- A1 and B7 together need a fitted p-curve in phase 4 (Q4).
- C10 and PR #12's one-ID rule conflict if operands survive (Q7).
- B1's note says the winding check should skip markers; it must follow them
  (2.10).
- C6 waits for the body kind before allowing sheets; that alone isn't enough
  (2.13).

In design.md, apart from the stale text in group 1:
- It calls all analytic intersections closed-form (2.9).

In other documents, which aren't this draft's to change:
- enhancements.md says that phase 3 brings segment intersection. No phase 3
  task does; it comes with phase 5.
- decisions.md, PR #72: "reversing a face is a flag flip" (2.6).
- The overlap draft repeated that flag-flip claim. It is corrected in
  [phases-4-5-overlap.md](phases-4-5-overlap.md).
