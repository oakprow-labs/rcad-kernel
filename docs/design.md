# Kernel Design

## Scope

A from-scratch B-rep CAD kernel in Rust. Priorities, in order: correctness,
then extensibility toward feature-history preservation, then performance.

**Goal.** The kernel should do at least what comparable kernels do, the open
ones first (OpenCascade is the main measure), and do it better where it can.
This doesn't change the priorities: correctness still comes first, so a case
the kernel can't yet get right is refused with a typed error. Such an error is
a stage, not the end state. Each one either names the task in plan.md that will
remove it, or is listed under Non-goals with the reason.

## Non-goals

Explicitly out of scope, so work doesn't drift into them:

- Sketcher, constraint solver, or 2D geometric constraint handling
- Mesh-based (polygon-soup) modeling — this is an exact B-rep kernel
- Assemblies and assembly-level structure
- Mesh repair, healing, or import of dirty geometry
- Direct/synchronous modeling: recognising features in a body that has no
  history, or keeping relations between its faces as one is moved. Offsetting,
  drafting or filleting a chosen face or edge works on any valid body, imported
  or not
- Any UI, app shell, or rendering beyond producing tessellation output
- File formats other than the feature tree's own document, STL and
  3MF for meshes (written only), and the debug JSON, all below. No mesh
  formats on import, and no `.brep`, which only rcad's own tests read (Testing
  strategy)

Free-form surfacing (NURBS, lofts, G2 continuity) *is* in scope — later
phase, not out of scope. See NURBS and free-form surfaces below.

## Phasing

- **Phase 1 — scaffolding, primitives, structure.** Workspace layout, arena
  storage, geometry primitives, halfedge topology, Euler operators, basic
  solid construction, JSON round-trip for test shapes. Invariant checks use
  tolerance-based `f64` comparisons as a known-temporary placeholder.
- **Phase 2 — exact arithmetic.** Make the decisions that build topology
  exact: which side of a line or plane a point lies on, and whether two
  vertices coincide. Both are computed from coordinates with adaptive-precision
  arithmetic (Shewchuk). Comparisons that model geometry within a tolerance
  stay `f64`: whether an extent is zero, whether axes are parallel, whether an
  angular range exceeds a turn. No change to the topology structure's shape.
  Callers of the exact decisions change, because an exact answer needs the
  coordinates, not a value already rounded from them.
- **Phase 3 — NURBS and fitting**, decomposed in [plan.md](plan.md).
- **Before and alongside phase 4 — shared tracks.** Each part is done before
  the first task that needs it. Per-entity tolerance; free
  halfedges and a body kind; the remaining analytic surfaces, with the ellipse
  and rigid moves; and shared groundwork: inverting a body, the geometric
  validity check, test bodies.
- **Phase 4 — construction operations.** Surfaces and bodies built from
  curves: ruled, extruded, revolved, lofted and swept. Needs phase 3 and the
  tracks.
- **Phase 5 — boolean operations.** Needs phase 2 for its exact decisions,
  phase 3 for fitting intersection curves, and the tracks. Its first stage,
  on planes and cylinders, does not need phase 4; spline operands do.
- **Features phase — chamfers, fillets, offsets, shelling and draft.** Changes
  to an existing body. Needs phase 5's intersections, its splitting of edges and
  faces, and its check for faces that cross, which must also cover edges against
  spheres, cones and tori. Comes before the feature tree, so that the tree has
  real features to replay. Holes, patterns, splitting by a plane and thickening
  a sheet belong to it too.
- **Phase 6 — feature tree.** Parameters, replay, persistent naming, undo and a
  saved form. Needs booleans, and the features phase for its blends.
- **Phase 7 — tessellation**, with STL and 3MF export. Its first stage, planes
  and cylinders with STL, runs beside phase 4, so that results can be looked at
  early.

This split exists so "is the structure right" and "is the structure exact"
are reviewed as separate efforts, rather than one task trying to be both.

## Conventions

Fixed early because they're expensive to change and cheap to state.

- **Units.** Model space is millimetres. `1.0` means 1 mm. Millimetres
  rather than Parasolid's native metres because mechanical
  CAD is mm-native; the unit choice matters far less than the
  tolerance-to-size ratio below.
- **Orientation.** Face normals point *outward* from solid material. A
  face's outward normal is its surface's normal, reversed when the face's
  `same_sense` flag is false. Outer loops wind counter-clockwise viewed from
  outside the solid; inner loops (holes) wind clockwise.
- **Handedness.** Right-handed coordinate system throughout.
- **Parameter domains.** Curves and surfaces expose their own parameter
  ranges rather than assuming normalized `[0,1]`; normalization happens at
  call sites that need it.

## Tolerance model

Defaults are chosen to match Parasolid's published precision conventions.
For geometry produced to them, being *tighter* than the source kernel is
actively harmful: a gap well within
Parasolid's tolerance reads as a real gap here, turning valid bodies into
leaky ones. These are published conventions from Parasolid's documentation,
not licensed technology.

**Tier 1 — kernel precision.** Two points are coincident below `1e-5` mm
(Parasolid's `1e-8` at metre base unit). Directions are parallel below
`1e-11` radians.

**Tier 2 — per-entity tolerance.** A vertex or an edge may carry its own
linear tolerance, looser than the model's. An entity without one uses the
model's. Two things need it: imported geometry, and edges whose curve or
p-curves are fitted, such as intersection edges. This is how tolerant modeling
works in Parasolid and ACIS.

- **Storage.** On the vertex and the edge themselves, and in their records.
  Faces and halfedges carry none. Rejected: a side table, which every
  operation would have to carry along. Only the linear tolerance is per
  entity; angles are always compared at the model's.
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
  An imported body's model tolerance is the one it was imported at. The value
  is settled by trying it on real imported files.

**Tier 3 — tessellation/chord tolerance.** Typically `0.001`–`0.1` mm,
controls triangle density for display and CAM. A completely separate
concern from modeling tolerance and must not share a type with it.

It is two values, a distance and an angle. The distance holds both ways: no point
of the mesh is further from the body, nor of the body from the mesh, than it plus
the body's own tolerance. The angle bounds how far the surface turns across one
step, because a small distance alone says nothing about a facet's direction. The
caller gives both. There is no default yet, since one is easy to add and hard to
change.

**Import tolerance** is looser still — incoming files are dirtier than the
kernel that wrote them. OpenCascade's readers default to `1e-4` mm for
exactly this reason, a thousand times looser than its internal confusion
value. Strict internally, forgiving at the door.

### Dynamic range

The tolerance-to-model-size ratio is the real constraint, not the absolute
number. Parasolid pairs `1e-8` precision with a `1000`-unit size box for a
ratio of `1e11`. At mm base units, `1e-5` mm precision gives a maximum
model extent of ~1 km — ample for anything in scope.

Tolerance is therefore a **per-model configurable value with a documented
dynamic range**, not a hardcoded constant. `f64` carries ~15-16 significant
digits; a `1e11` ratio leaves four digits of guard band, and that budget
must be respected rather than assumed.

### Validity rules that follow

- **Transitivity.** Linear precision must be transitive. If A and B are
  coincident, and B and C are coincident, but A and C are not, the body is
  invalid. This is a concrete `validate()` check and a non-obvious one.
  When vertices carry different tolerances, each pair is judged at the larger
  of its two, and the rule doesn't change: the result must still be
  transitive. So a loose vertex that coincides with two tight ones, which are
  apart from each other, makes the body invalid: it can't say which of the two
  it is. It follows that loosening a vertex can invalidate a body that was
  valid, and an operation that loosens one must check its neighbourhood again.
  Rejected: exempting mixed triples, which would hide exactly the ambiguity
  the rule exists to find.
- **100x guard band.** Geometry not *intended* to be coincident should be
  separated by more than 100x linear precision (and 100x angular for
  parallelism). Raw precision is a floor to stay away from, not a target to
  design against.

## Storage and identity

Two different identity concerns, easy to conflate and important not to:

- **Arena storage with generational indices.** Halfedge structures are
  cyclic and cannot be expressed with Rust references or `Box`. All
  topology entities live in arenas (one per entity type), referenced by
  generational index (`slotmap`-style: index + generation counter, so a
  stale handle to a freed slot fails rather than silently aliasing a new
  entity). These handles are *internal* and may change across any
  operation that rebuilds topology.
- **Stable IDs for feature history.** Separately, every entity carries a
  persistent ID assigned at creation, never reused and never renumbered.
  saved bodies, meshes and selections refer to them. Arena handles are for
  traversal; stable IDs are for persistence. An operation run again makes new
  entities with new IDs, so surviving a *replay* takes the feature tree: it
  recognises what it made before, by name, and gives it back its ID before
  anyone sees the result.

The mapping between the two is maintained by the kernel. Downstream code
that needs to remember an entity across an operation must hold a stable ID,
never an arena handle. This distinction is a phase 1 decision because
retrofitting stable IDs onto a structure that only has arena handles means
touching every operation.

**Identity through an operation.** When an operation builds a result from
existing bodies, a face or edge that is kept whole keeps its ID. When one is
split, every piece gets a new ID, and the kernel records which entity it came
from. The record is history: it is saved with the body, and may name an entity
that no longer exists. Rejected: letting one piece keep the parent's ID, which
makes the choice of piece part of the model's meaning. A trimmed face is a piece
even when only one is left. Rejected: keeping the ID in that case, because a
slightly wider cut that leaves two pieces would then change the names. A face,
edge or vertex that is moved and not split, as by an offset or a draft, keeps its
ID: one old entity is one new one, so there is no piece to choose. An entity can
have more than one parent. An edge merged from two coincident ones records
both, and an intersection edge records the two faces that made it.

**One change report.** Every operation that makes or changes a body returns the
same kind of report with it, defined in `kernel`:
- each face, edge and vertex of the result has exactly one entry: kept, moved, a
  piece of one entity, merged from several, or made, with what it was made from;
- each entity of each operand has exactly one fate: kept, moved, in pieces, merged
  or removed.

An operation made of several steps returns one report for the whole. The parent
records above stay with the body, and the report is the full account of one
operation. Later, the feature tree binds to it. Rejected: a report type for each
operation, which the feature tree would have to know one by one.

## Topology representation

Standard DCEL (doubly-connected edge list), extended to 3D with faces
carrying surface references:

- **Vertex** — position (a `geometry` point), one outgoing halfedge handle,
  or none for a vertex with no edges yet
- **HalfEdge** — origin vertex, twin, next/prev within its loop, parent
  loop, and a **p-curve**: the halfedge's path in the (u,v) parameter space
  of its face's surface
- **Edge** — the twin pair, a distinct arena type holding the 3D curve. Its
  `halfedge` is the one that runs along the curve; the twin runs against it
- **Loop** — boundary of a face (one outer loop, zero or more inner loops):
  an ordered cycle of halfedges, or a lone vertex with no edges. The lone
  vertex is what MVFS creates, and a hole can shrink to one point
- **Face** — its loops, a reference to its underlying `Surface`, and
  `same_sense`: whether the surface's normal points out of the solid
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

**P-curves are not optional.** A trimmed surface needs its boundary
represented in the surface's own parameter space, not only in 3D. OpenCascade
calls these p-curves or curves-on-surface; Parasolid calls them SP-curves and
attaches them to edge fins. The 3D curve and its p-curve must stay consistent
within tolerance. This is a phase 1 structural decision because retrofitting
it touches every topology operation.

A p-curve is stored on its halfedge and shares its edge curve's parameter: the
same domain, and the same point within tolerance at every `t`. Both halfedges'
p-curves therefore run the way the edge's curve does.

Halfedge chosen over radial-edge on the assumption that early phases are
manifold only: at most two faces meet at an edge, and the faces round a vertex
form one fan, which may be open at a boundary. That covers solids and sheets.
Radial-edge is the migration path if non-manifold bodies become a
requirement, such as three faces meeting at an edge; these types should be
shaped so that migration doesn't force a rewrite of everything downstream.

## Topology construction — Euler operators

Topology is **not** built by hand-wiring handles. All construction and
modification goes through Euler operators (Mäntylä's MVFS, MEV, MEF, KEMH,
and their inverses), which maintain the Euler-Poincaré invariant by
construction:

    V - E + F - (L - F) - 2(S - G) = 0

A shell with open boundaries counts each opening as one more face:

    V - E + F + B - (L - F) - 2(S - G) = 0

where `B` is the number of cycles of free halfedges. For a solid `B` is 0.

This is how production kernels guarantee a solid can't be driven
non-manifold by a malformed sequence of edits, and it matters more for
"rock-solid from the start" than exact predicates do — predicates stop
*numerical* misclassification, Euler operators stop *structural*
corruption. Direct handle manipulation outside these operators is a bug,
not an optimization. The one exception is loading: `Body::from_record` links
the entities of a saved or imported body itself, and refuses one that fails
the structural check.

The operators guarantee structure, not geometry. They don't check that curves
meet their vertices, or that p-curves match them.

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

`validate()` is then a defence-in-depth check, not the primary safety
mechanism. It has two levels:
- `validate_structure()`, for a body part-built with the operators: links,
  twins, closed loops, the Euler formula for each shell, one fan of faces at
  each vertex, finite positions, and transitive coincidence;
- `validate()`, for a finished body: all of that, plus each loop winding the
  right way for its face's sense. Loops it can't judge exactly are skipped and
  documented: loops that mix lines and arcs, spline p-curves, and lone
  vertices.

**Geometric validity** is a further level, for a finished body whose shapes
must also fit together:
- each vertex is at the end of each of its edges' curves;
- each p-curve, mapped through its face's surface, follows its edge's curve at
  the same parameter;
- each p-curve lies in its surface's domain, and has its edge's domain;
- each shell of a solid has a positive volume, larger than the error of
  measuring it (until voids are modelled).

Distances are judged strictly (`<`) at the larger tolerance of the entities
compared. The level is separate because it evaluates geometry along every
edge. It samples each smooth piece, so it finds faults and is not a proof. It
doesn't find loops or faces that cross themselves or each other: that needs
intersection, and comes after phase 5 builds it.

## Numeric foundations

Two different notions of "exact" apply, and they must not be conflated:

- **Topological predicates** — orientation tests (`orient2d`, `orient3d`):
  which side of a line/plane a point falls on. These are exactly decidable
  with adaptive-precision arithmetic. The implementation is our own, in three
  stages: an `f64` filter with Shewchuk's error bounds, then his expansion
  arithmetic, then exact integers where expansions could overflow or
  underflow. It is exact for every finite input. Rejected: the `robust` crate,
  a dependency that is exact only without overflow or underflow.
  (`incircle`/`insphere` are Delaunay predicates. They serve tessellation, not
  B-rep classification. When tessellation needs one, it goes in `numeric` beside
  the others.) After phase 2, no `f64` comparison decides topology:
  - orientation and vertex coincidence are exact;
  - every other comparison is listed in `docs/adr/` as tolerant modeling,
    with its reason.
- **Vertex coincidence** — whether two points are closer than the linear
  tolerance. This is a distance against a tolerance, not a sign, but it can
  still be decided exactly from the coordinates: the sum of squared
  differences against the tolerance squared, without rounding. It stays
  non-transitive, so `validate()` keeps checking transitivity.
- **Curve/surface intersections** — not exactly solvable in general;
  they're transcendental. These use tolerant modeling: every geometric
  entity carries an explicit tolerance, and topology is built to be
  numerically consistent *within* that tolerance, never via scattered
  ad-hoc epsilons. Tangent, coincident and singular contacts are handled as
  cases of their own, one kind at a time; a kind not handled yet is a typed
  error. Geometry is never perturbed to avoid them: that moves it by more than
  the tolerance, and a face lying on another face is an answer the caller
  needs, not a tie to break. Simulation of Simplicity — consistent
  symbolic perturbation — is kept in reserve for ties in exact predicates on
  planar data. It can't decide contacts between spline surfaces.

`Tolerance` is introduced in phase 1 and threaded through from the start. Its
helpers take values already computed in `f64` (a length, an angle). They stay
as they are, for tolerant modeling. The exact decisions are separate functions
in `numeric` that take coordinates, so their callers change in phase 2.
Rejected: making `Tolerance` the only seam, which cannot be exact, because
rounding has already happened before its helpers see the value.

## Geometry layer

`Curve` and `Surface` traits, structurally separate from topology, so the
structure and its operators never depend on a concrete curve or surface. Two
things look at which shape it is, through its record: saving, and the winding
check, which is exact for lines and circles only.

**Dual representation.** Analytic surfaces (`Plane`, `Cylinder`, `Sphere`,
`Cone`, `Torus`) stay distinct types *alongside* NURBS rather than being
converted to NURBS. This is what every major kernel does: many
analytic-analytic intersections have closed-form curves (plane ∩ cylinder is
a circle, an ellipse or lines, exactly), while NURBS ∩ NURBS requires
iterative numerical marching. Converting a plane into a NURBS patch discards
exactness for nothing.

`Sphere`, `Cone` and `Torus` join `Plane` and `Cylinder` alongside phase 4,
before the tasks that need them, with `Ellipse` and its 2D form for p-curves. They follow the rules `Circle` and
`Cylinder` set: angles in radians, finite domains of at most one turn,
parameters that never wrap, an explicit seam, and a normal that points away
from the axis or centre line unless the face's sense reverses it. An ellipse's
parameter is its angle, not its arc length. A cone stops at its apex
and never covers both sides of it. A torus's tube radius is strictly less than
its ring radius, so it doesn't touch itself. It may reach or pass the ring radius
only when the torus's domain stays on the outer part, off the axis, which never
touches itself either. Rounding the end of a shaft by half its radius or more
needs this. Rejected: refusing it, which refuses ordinary pins; and a spline
there, which gives up an exact surface.

**Rigid moves.** A body can be moved by a rotation and a translation. Every
shape keeps its type and its parameter, so p-curves don't change. Mirroring
and scaling are not rigid moves: a mirror also reverses every loop, and
scaling changes what the tolerance means.

**Derivatives to order 2, minimum.** The trait exposes
`derivatives(u, v, order)`, not just `evaluate()` and `normal()`.
High-quality free-form surfaces require G2 (curvature) continuity, not just
G1 (tangent). Designing the trait with only first derivatives means
rewriting it later.

**Degenerate boundaries** are a first-class case, not an exotic one. A cone
apex, a sphere pole, and a sharp edge on a lofted surface all collapse a
surface boundary to a line or point, leaving the normal undefined there.
They are marked explicitly rather than being discovered by numerical accident.
A collapsed side is a **marker on a loop corner**: at the vertex the side has
shrunk to, the corner holds the p-curve along that side. It is not an edge. It
has no twin and no 3D curve, and the Euler count doesn't see it.

- Anything that follows a loop through (u, v), such as the winding check, goes
  along the marker's p-curve.
- Anything that follows edges, twins or fans of faces passes it by.

A side is collapsed when all of it is strictly closer to one vertex than
the linear tolerance. A longer side is an ordinary edge, and an operation that
would build one shorter than the guard band returns an error. When the normal
there counts as undefined is phase 3's shared rule, below.

Rejected: a flagged edge with a zero-area face, a false face every algorithm
must skip; and a flagged edge without a twin, which breaks the rule that every
edge has two halfedges.

Phase 1 implementors: `Line`, `Plane`, `Circle`, `Cylinder`. An arc is a
`Circle` with a shorter domain, not a type of its own. The
curved pair is deliberate — a line/plane-only phase 1 can only build boxes,
which under-tests the trait boundary. A cylinder (planar caps, one curved
lateral face, circular edges, a seam) is the smallest shape that exercises
the whole stack.

## NURBS and free-form surfaces

Phase 3, in progress. Curves and the fitting solver exist; surfaces and the
fits themselves are still to come.

Phase 3 is decomposed into tasks 21-33 in [plan.md](plan.md), from the
planning brief [drafts/phase-3.md](drafts/phase-3.md) and the research behind
it. Where the brief differs from this document, this document holds.

Target validation case: **lofted free-form surfaces through spline
sections.** They stress several things at once — dense point-set input, G2
continuity requirements, high-curvature regions, and a sharp or near-cusp
edge that is a degenerate boundary.

Required machinery:

- Rational B-spline curves and surfaces up to degree 25, the limit
  OpenCascade also uses; knot vectors and knot insertion. Degree elevation
  arrives in phase 4, with lofts: fitting takes its degree from the caller,
  so only making loft sections compatible needs it
- de Boor evaluation (numerically stable) for points. Fitting needs the
  basis-function values themselves, so those are computed too, but never
  used to evaluate a point
- **Fitting and approximation** — interpolation and least-squares fitting of
  a spline through point data to a specified tolerance. This is a separate
  concern from evaluation and gets its own crate: evaluation answers "given
  a curve, where is it"; fitting answers "given points, what curve". ACIS
  keeps a distinct `SPAresfit` tolerance for precisely this reason
- **Construction operations** — loft/skin through sections, sweep, ruled
  surfaces. A loft passes a surface through sections, so these are
  surface-producing operations, not primitives

Choices for phase 3. Each is expensive to reverse, because saved data or many
callers depend on it. The tasks that make them record the rejected
alternatives in `docs/adr/`:

- **Storage.**
  - Control points and weights are kept as a pair, never pre-multiplied, so
    positions read back exactly.
  - Weights are strictly positive. A negative weight takes a curve outside its
    control points, and its bounding box is then wrong.
  - Knots are a flat list, compared exactly and never rescaled, because a
    p-curve shares its edge's parameter.
  - Ends are clamped only. `KnotVector::new` refuses any other form
    (`NotClamped`). Converting one needs knot insertion and the control
    points, so it is a separate operation on a curve, not part of
    construction. Parameters never wrap.
  - A knot is at most 2^20 in magnitude, and an interior knot is repeated at
    most `degree` times, so a spline is always continuous.
  - Trimming inserts knots rather than adding a separate domain.
- **2D and 3D.** Parameter-space and model-space splines are separate public
  types over one private core, so neither can pass for the other.
- **Derivatives.** Rational derivatives use the quotient-rule recurrence, up
  to the existing order cap of 16. They never vanish above the degree, so
  there is no degree-based cap.
- **Undefined normals.** One shared rule decides when a normal is undefined
  rather than poorly conditioned. It compares `|S_u × S_v|` with the largest
  `|S_u|` and `|S_v|` over the face, scaled by tolerance over the face's own
  size, which the caller supplies. At the threshold the normal is undefined
  (`<=`).
  Rejected: an angle-based test, because at a sphere's pole `S_u` and `S_v`
  stay perpendicular while both shrink to zero.
- **Fitting.**
  - It has its own tolerance type.
  - Parameterization is the caller's choice, defaulting to centripetal.
  - The solver is a banded least-squares solve by Givens QR, with a rank
    check. Rejected: normal equations, which lose accuracy as the square of
    the condition number without saying so.
  - A tolerance that isn't met is an error, not a flag.
  - The maximum-error claim is exact at the data points, and a convex-hull
    bound between them.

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
  p-curves are converted together or not at all. An edge between an
  analytic face and a spline one keeps the analytic curve and its angle. Its
  p-curve on the spline face is fitted, and the error is the edge's
  tolerance.
- **Lofts are exact at their sections.** A loft passes through every section.
  If that needs a weight that isn't positive, it is an error, not a clamp.
- **The caller pairs the sections up.** Each section has the same number of
  segments, or the loft is refused by name. The kernel makes degrees and knots
  compatible, and lines up the start of closed sections for least twist.
  Compatibility builds new curves, and the loft's edges and p-curves come from
  the surface, so no stored p-curve loses its parameter. Rejected: guessing
  which segments correspond, as the only way to loft.
  This is the strict core, not all there is. Two helpers sit in front of it:
  one splits sections at matching points the caller gives, and one proposes
  matching points. A proposal is returned for the caller to inspect or change,
  and is never applied silently.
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

## Error handling and FFI constraints

The kernel is cross-platform (iOS, macOS, Linux, Windows and others) and is
consumed over FFI, and panics cannot safely unwind across an FFI boundary.

- Fallible operations return `Result` with a typed kernel error. Euler
  operators, geometry evaluation outside a parameter domain, and
  `validate()` are all fallible.
- Panics are reserved for genuine internal invariant violations — bugs,
  not user input. They are never a control-flow mechanism.
- Kernel crates avoid dependencies that don't build on every target (iOS,
  macOS, Linux, Windows and other cross targets). `std` is fine; `no_std` is
  not a goal.
- No global mutable state, so multiple kernel instances can coexist in one
  process.

## Serialization

A `serde` JSON representation of topology + geometry, added in phase 1, so
test shapes can be built, diffed, and inspected without any rendering layer
or app shell. Curve and surface records live in the `records` crate (Crate
layout).

This is a **debug and test format, not a persistence format** — no
stability guarantee across versions, no migration path. Real persistence for a model with its history is
the feature tree's document, below. Keeping that explicit prevents the JSON
from accreting compatibility obligations it was never meant to carry.

**A document of the feature tree has its own format,** with a version, and later
versions always read it. It holds the steps, not the bodies, so it doesn't depend
on the debug format: loading it runs the steps again. It also holds the labels
and IDs already given out, so that they stay the same. An imported body is a step
too, and the document keeps the file's text, since a path breaks when the file
moves. Rejected: the debug JSON, which makes no such promise.

## STEP

STEP support has been removed and is not on the current roadmap.

## Feature tree

A document is a list of parametric operations, its features. Each takes values,
bodies made by earlier ones, profiles, and references to faces and edges of those
bodies. Running the list gives the bodies. It has its own crate, `history` (Crate
layout).

- **Inputs point backwards.** The graph is read off the inputs, so it has no
  cycles. Rejected: a free graph with a cycle check, which has no order to show
  and no answer to "the body before this feature".
- **A body is consumed once.** Using it twice takes a copy feature, whose
  entities have names of their own. Rejected: copying silently, since a reference
  could then mean either.
- **Labels, not positions.** Features, parameters, profile curves and entries in
  a list each have a label that is never reused. Rejected: indices, which shift
  when something is inserted.
- **Profiles** are labelled lines and arcs whose numbers may be parameters, or
  simple arithmetic on them. There is no constraint solver (Non-goals). One may
  sit above the kernel and set the parameters, as long as it keeps the labels.
  Rejected: profiles wholly outside the tree, which loses the names of the sides
  made from them.

**Persistent naming.** When the model is rebuilt, each reference must find the
face or edge that the user meant. No scheme is fully robust. Ours prefers an
error to a guess, because nobody notices a wrong binding.

- A reference stores what made the entity (the feature, the part it plays there,
  and labels in the document), not an ID. The change report says where each
  entity of a result came from, and the tree carries these origins along through
  trims, splits and merges.
- Pieces with one origin are told apart by the faces around them and the
  direction in which an edge is used, as they were when the user picked.
  Positions and sizes are never used, since they change with every parameter.
  Rejected: scoring the best match, which can't tell when it is wrong.
- All pieces of what was picked are taken where a set makes sense: if a filleted
  edge is split, both pieces are filleted, and the result says so. Where only one
  entity will do, or the evidence conflicts, it is an error that lists the
  candidates. Rejected: an error on every split, which would stop everyday edits.
- A pick that could not be found again is refused when it is made. The caller can
  take the whole group instead.
- What a reference finds depends on the document's steps alone, not on the order
  in which they were edited. Rejected: matching each result with the one before,
  by which the same steps could give different bodies.

**Steady IDs.** The document keeps a table from each entity's name to its stable
ID, and a replay gives a known name its old ID back. Entities whose names can't be
told apart get new IDs. The table only grows, so an ID never changes its meaning.
Rejected: new IDs on every replay, which would discard every mesh and selection
on every edit. An equal ID doesn't mean an unchanged shape. A comparison of two
results says which entities are the same, changed, added or removed.

**Replay.** Each feature's result is kept, and only what an edit can affect is run
again. An undo puts the earlier list of steps back. Rejected: running operations
backwards, which needs an inverse for each.

**Failure** of one feature blocks what depends on it, and nothing else. It is never
skipped silently, but the user may suppress it. Rejected: going on without it,
since later features would be bound to a body that nobody designed.

## Boolean operations

Target approach: **face-face intersection + reclassification**, as used by
Parasolid, ACIS, and OpenCascade. Compute intersection curves between face
pairs, split faces along them, classify each resulting piece as inside,
outside, or on the other solid's boundary facing the same or the opposite
way, and keep what the requested operation calls for.

**Exact and tolerant.** Orientation and vertex coincidence are exact, on the
stored coordinates, as in phase 2. Whether a point lies on a surface, how
closely a curve follows two surfaces, and whether a piece lies on the other
boundary are tolerant. An exact sign there would only report the rounding of
the stored coordinates. Every tolerant comparison is listed in `docs/adr/`
with its reason.

Of the three common industry approaches — this, BSP-tree CSG, and
arrangement-based/Nef polyhedra — it's the only one that stays NURBS-native
rather than forcing early tessellation to polygons, which is required for
feature-history preservation.

The algorithm is **not user-customizable**, matching NX/SolidWorks/CATIA.
Boolean robustness comes from hardening one code path against edge cases
over years; a pluggable algorithm multiplies that surface for a
customization users don't want. The legitimate customization axis is
**tolerance** (how aggressively near-coincident geometry merges), exposed as a
parameter of the operation.

**Scope.** Union, intersection and subtraction of two solid bodies. The result
is a body that passes `validate()` and the geometric validity check, or a typed
error. Never a best effort: a wrong body is worse than an error.

**Operands are checked.** The kernel is called over FFI and can't trust its
caller, so both operands are validated in full, and a bad one is
`InvalidOperand`. An option to skip this can come later, if profiling shows
that it matters. Two limits are checked as well, each with its own
error. An operand's extent may be at most the dynamic range (1e11) times the
tolerance. Features the operation finds close together without being
coincident must be more than 100x the tolerance apart, and exactly 100x is
refused.

**Assembly.** Splitting a face leaves pieces with open boundaries. The result
is sewn together from the pieces that are kept, along the edges where they
were cut. Which edges pair up is known from the cut, not found again by
distance. Subtraction uses the second body inverted.

**Identity.** Pieces follow the rule in Storage and identity: whole entities
keep their IDs, and pieces get new ones with their parent recorded. The
operation consumes its operands, so that no ID is on two live entities. A caller
who wants one later keeps a saved copy. Operands that share an ID are
`InvalidOperand`.

**Stages.** Surfaces and contacts are added one kind at a time. Until a kind is
supported it is a typed error that names the faces, so that a caller sees a
refusal and not a wrong result.

1. Planes and cylinders, with coincident and tangent contacts between them.
2. Spheres, cones and tori.
3. NURBS faces, from lofts, sweeps and imports: first where the surfaces cross
   cleanly, then tangent and coincident ones.

The first version also refuses results with a void, until nested shells are
modelled, and sheet operands, until booleans on sheets are designed. These are
stages too, not limits of the approach. An empty result is valid, and is a
body with no shells. A result in separate pieces is one body with
several shells. A result that would be non-manifold, such as two blocks that
share only an edge, is an error for as long as the kernel is manifold only.

## Features

Chamfers, fillets, offsets, shelling and draft change an existing solid, whether
it was built here or imported. Each returns a body that passes `validate()` and
the geometric validity check and doesn't cross itself, or a typed error. A call is
all or nothing: there is no partial result, and a failed call changes nothing.
Each error names the faces or edges concerned and, where it can be computed, the
largest size that fits.

**Two kinds of change.**

- **An edge becomes a face** (chamfer, fillet). The curves where the new face
  touches its neighbours are computed first, and the topology is rebuilt on the
  spot with Euler operators. Rejected: subtracting or adding a wedge with a
  boolean. A fillet touches its neighbours tangentially, and finding a tangent
  contact by intersection loses most of the precision that the closed form has.
- **Faces get new surfaces** (offset, draft, the inside of a shell). The topology
  stays. A sharp edge becomes the intersection of its two new surfaces; a smooth
  edge moves with its faces and isn't intersected again. Rejected: intersecting
  every new surface with every other, which throws away what is known.

**Exact where the type exists.** A fillet is the envelope of a ball that rolls
along the edge. If the ball's centre runs along a line, the face is a `Cylinder`;
along a circle, a `Torus`; at a corner where it stands still, a `Sphere`. A
chamfer is a `Plane`, a `Cone` or, between circles of one radius, a `Cylinder`.
The offset of an analytic surface is the same type with the same (u, v).
Everything else is a spline fitted to the caller's tolerance, or an error.
Rejected: a surface type defined as the offset of another, which would bring its
own singular points into every algorithm.

**What fits.** A change fits when what is left of each face is wider than the
guard band, 100x the tolerance; exactly 100x is refused. A face used up exactly
is an error of its own, until it is supported.

**Sharp by default.** Offsetting extends neighbours until they meet. Rounded
outside corners are a sharp offset followed by fillets.

**Shelling** offsets a copy of the body, keeps the opened faces in place, and
joins the two along the opening. The contact between them is known, so it isn't
searched for. With no opening, the result is a solid with a void, and is an error
until voids are modelled.

**Draft** gives a face a stated angle to the pull direction, and keeps it where it
crosses the neutral plane. The angle is the result's, not an amount to turn by.

**Identity.** The rules are those of Storage and identity, and the operation
consumes its operand, as a boolean does. A face that loses a strip is a piece, so
one fillet gives both its neighbours new IDs, with their parents recorded. A new
face records the edge or vertex that it replaces, and the inside of a shell the
outside.

**Stages.** First, edges and faces whose result is exact, which covers most
machined parts. Then faces that disappear, harder corners, fitted blends, variable
radius, and spline faces. A fillet where a curved wall meets a slanted plane or
another cylinder needs a fitted blend, so it isn't in the first version. Until its
stage, each is a typed error.

**Built on these and on booleans.** Linear and circular patterns, simple,
counterbored and countersunk holes, splitting by a plane, and thickening a sheet
into a solid are in this phase. Ribs come later. Threads get no operation of their
own: a helical sweep and a boolean make one. Wrapping and embossing are not
planned.

## Rendering boundary

The kernel exposes tessellation output (triangle meshes) only. No `wgpu`
types or GPU-specific data appear in any kernel crate, `tessellate` included.
Planes and cylinders come first, beside phase 4; the rest is phase 7.

**Meshes.** Each edge is divided once and both its faces use those points, so a
solid's mesh is closed by construction. Rejected: meshing each face alone and
joining the meshes by distance, which can leave gaps or join the wrong points. A
mesh with a gap is never returned: a face that can't be meshed is an error for the
body. Each triangle, edge line and point carries the stable ID of what it came
from. Positions are `f64`.

**Checks.** Tessellation checks for itself that the points it uses on each surface
meet their edges within the tolerance, and that each loop winds the right way. So
its first stage doesn't wait for the geometric validity check, and these checks
stay when that exists.

**Method.** Tessellation runs on the CPU, in `f64`, and is adaptive: denser where a
surface curves more. One mesh serves display, picking and files. Rejected:
evaluating patches in compute shaders, the only form of GPU tessellation WebGPU
allows. It works in `f32`, can't share edge points exactly with a mesh made on the
CPU, and can't feed file export without being read back. It may return as a
display-only refinement if the CPU proves too slow.

**Mesh files.** The same meshes can be written as STL and 3MF, for printing and
for tools that read nothing else. They are one-way outputs, not a substitute for
saving and loading: a mesh is never read back as a body. The writers are our own code.

- **STL** holds `f32` coordinates, which lose precision far from the origin. If a
  point would move by more than a limit, it is an error. The limit is the chord
  distance unless the caller gives another, and the caller may have an origin
  subtracted first. Rejected: only reporting it, which nobody would read.
- **3MF** waits until the terms of its specification, and of those it builds on,
  have been read and recorded. No schema text is copied.

## Crate layout

- `numeric` — `Tolerance`, exact orientation predicates and exact coincidence,
  and later, for tessellation, the exact in-circle test; depends on nothing
- `geometry` — `Curve`, `Curve2` and `Surface` traits; `Line`, `Plane`,
  `Circle`, `Cylinder` and the 2D shapes for p-curves; over `numeric`
- `nurbs` (phase 3) — B-spline/NURBS curves and surfaces, knot machinery;
  over `geometry`
- `records` — the saved form of every curve and surface: closed record enums,
  building shapes from records and records from shapes; over `geometry` and
  `nurbs`
- `topology` — arenas, halfedge structure with p-curves, Euler operators,
  `validate()`; saves bodies through `records`
- `fit` (phase 3) — point-set interpolation and least-squares approximation;
  over `geometry` and `nurbs`
- `shape-checks` — unpublished test support: the checks every curve and
  surface must pass; over `geometry`
- (beside phase 4) `test-brep` — unpublished test support: reads text `.brep`
  files for tests that compare with OCCT; over `topology`
- (phase 4) `construct` — surfaces from curves: ruled, extruded, revolved,
  lofted, swept; over `numeric`, `geometry`, `nurbs` and `fit`
- (phase 5) `intersect` — intersections of curves and surfaces; over
  `numeric`, `geometry`, `nurbs` and `fit`
- (features phase) `blend` — offset surfaces and the surfaces of chamfers and
  fillets; over `construct` and `intersect`
- (phase 4) `kernel` — operations that build or change bodies: construction,
  booleans and features; over `construct`, `intersect`, `blend` and `topology`
- (phase 6) `history` — parameters, the feature tree, replay and persistent
  naming; over `kernel`
- (beside phase 4) `tessellate` — B-rep → triangle mesh, with stable IDs; over
  `numeric`, `geometry`, `records` and `topology`, and later `nurbs` for spline faces
- (beside phase 4) `mesh-files` — STL and 3MF, written only; over `tessellate`

**Order.** Each crate depends only on those before it: `numeric`, `geometry`,
`nurbs`, then `records` and `fit`, then `topology` (over `records`),
`construct` and `intersect` (over `fit`), then `blend`, then `kernel`, then
`history`. `construct` and `intersect` know nothing of bodies or of each other,
and `blend` knows nothing of bodies, so all three can be tested on bare curves and
surfaces. `tessellate` is beside `kernel` too, with
`mesh-files` over it, so meshing a body needs neither the operations nor a file
format.

Operations on one spline, such as degree elevation, knot removal and reversal,
belong in `nurbs`. Fitting a p-curve at its edge's parameter belongs in `fit`.
Test bodies (box, cylinder, sheet, and placing them) are in an unpublished
test-support crate, like `shape-checks`, and are not a second modelling API.

Rejected: everything in `kernel`, which mixes surface mathematics with body
building and makes neither testable alone; and skinning in `nurbs`, which would
need `fit`, which is over `nurbs`. Rejected for the same reason as the first:
blend surfaces as a module of `kernel`. Rejected too: the feature tree in
`kernel`, which would then depend on a file format for imported bodies; and mesh
files in `tessellate`, which would tie meshing to file formats.

**Records sit above the shapes.** Each record enum is closed: one variant per
shape the kernel can save, so saving and loading are checked exhaustively by
the compiler (PR #33). For `nurbs` to be a crate of its own, with its
boundary enforced by the compiler, the enums must live in a crate that sees
both it and `geometry`. That crate is `records`. A shape trait cannot return
its own record, since `geometry` cannot name types above it, so `records`
recognises a shape by downcasting: every shape trait has `as_any()`, and
`records` matches on the types it knows. A shape it does not know has no
record. Record tags are shape names, not Rust paths, so the JSON format does
not change with the move.

Rejected:
- NURBS as a module of `geometry`, which is cheaper today but keeps the
  boundary only by convention, and makes a later split move more;
- a `record()` method on each trait, which would need `geometry` to depend on
  the crate above it;
- a visitor trait, which is more code for the same effect as downcasting;
- the open registry PR #33 rejected, which finds shapes by name at run time.

`fit` stays its own crate: it only builds NURBS shapes, has no records, and
keeps its solver out of the core.

## Licensing

The kernel is source available under the PolyForm Shield License 1.0.0, which
is not an open source licence. It includes a patent licence from the licensor.

Contributors sign the CLA in CLA.md, which keeps relicensing options open;
without one, the licence is effectively frozen by the contributor set.

## Testing strategy

- **Invariant-based.** In tests, every Euler operator sequence ends with a
  `validate_structure()` assertion, and every finished body with `validate()`;
  Euler-Poincaré is checked numerically, not just structurally.
- **Round-trip.** Build → serialize → deserialize → `validate()` → compare,
  for every test shape.
- **Known-hard numeric cases.** A corpus of hard inputs is recorded with its
  current answers, wrong ones included, before the algorithm that must get
  them right is written. Phase 1 did this for near-collinear, near-coplanar
  and near-coincident input, and phase 2's exact predicates fixed every case.
- **Property-based testing** for Euler operator sequences — random valid
  sequences should never produce an invalid solid. Done with a small seeded
  generator in the tests rather than `proptest`, so the kernel stays
  near-dependency-free; fixed seeds make every failure repeat. What this
  gives up is `proptest`'s shrinking to a minimal failing case.
- **Every result is checked for validity first.** Any body built by a
  construction, a boolean or a feature must pass `validate()` and the geometric validity
  check before a test asks whether it is the right body.
- **Independent oracles.** Expected answers come from code that shares nothing
  with the implementation: closed-form points and volumes, volume identities
  between union, intersection and difference, and membership of sample points
  worked out from the operands' own parameters. Other kernels are not used as
  an oracle, so that nothing is copied and every result can be reproduced from
  the repository. The next item is the one exception.
- **OCCT as a second opinion, only in tests that use `test-brep`.** The public
  repository `oakprow-labs/gangplank` runs OCCT (Open CASCADE) on simple shapes of
  our own. It writes each as a text `.brep` file, with the volume, area and
  validity that OCCT gives it. The tests build rcad bodies from the files and
  compare. Exact formulas come first wherever a shape has them. A difference is
  looked into, not taken as rcad's fault, and agreement is not proof. The files and
  numbers are stored in this repository, with gangplank's commit and OCCT's version
  beside them, so the tests run from this repository alone. Making the numbers again
  takes gangplank and OCCT too. Nothing of OCCT's is copied.
- **Corpus before algorithm.** Booleans and lofts get a corpus of hand-built
  hard cases and seeded generated families, recorded before the algorithm is
  written.
- **Both sides of every limit.** Each threshold is tested at the value, just
  under and just over, with `<` or `<=` stated.
- **Exact conics** are compared with analytic ones as sets of points, or
  through the map between angle and rational parameter, never at equal
  parameters.
- **Meshes.** Every mesh in a test is checked for closedness, Euler
  characteristic, distance to the shapes' own equations and, where there is one, a
  closed-form volume for its number of sides.

## Open questions (deferred)

- Radial-edge migration trigger (see Topology representation)
- The final growth limit for entity tolerances (provisionally 10x), settled on
  real imported files
- Voids, and booleans on sheet bodies (see Boolean operations)
- The check for loops and faces that cross themselves, once intersection
  exists

## References

Named for research and grounding, not as a substitute for the decisions
above. Search by name and standard number rather than relying on any one
archived link surviving; confirm what's current when actually looked up.

**How to use the kernel implementations listed here.** Read them for design
rationale — why an author chose a structure, what they found didn't work,
what an issue thread concluded. Record the reasoning in `docs/adr/`
in your own words, with attribution. Do not copy code, and do not paste
comments verbatim (a comment is authored prose, same as the code around it).
The ideas are free; the text is not.

- **ASME Y14.5** / **ISO 1101** — GD&T semantics; relevant once semantic
  PMI matters
- **IEEE 754** — floating-point semantics underlying all `f64` use
- Mäntylä, *An Introduction to Solid Modeling* (1988) — canonical reference
  for halfedge/DCEL, Euler operators, and the Euler-Poincaré formula
- Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust
  Geometric Predicates* — the filter and expansion stages of our predicates
- `robust` crate (crates.io) — Rust port of Shewchuk's predicates. Considered,
  not used (PR #59)
- `slotmap` crate (crates.io) — generational-index arena storage. Considered,
  not used (PR #8)
- Edelsbrunner & Mücke, *Simulation of Simplicity* — symbolic perturbation
  for true-degenerate cases. Nothing uses it yet
- Weiler, radial-edge data structure papers — non-manifold topology,
  relevant if migrating off halfedge
- CGAL Nef polyhedra / arrangement-based booleans — the approach not
  chosen; useful for understanding the trade-off
- Parasolid functional description, "Session and Local Precision" — source
  of the tolerance model above (transitivity, guard band, size box,
  tolerant/local precision)
- Capoyleas, Chen & Hoffmann, *Generic Naming in Generative, Constraint-Based
  Design* — telling pieces apart by their neighbours and by the direction in which
  an edge is used (see Feature tree)
- Piegl & Tiller, *The NURBS Book* — knot vectors, de Boor, fitting and
  approximation algorithms
- `truck` (ricosjp/truck) — existing open-source Rust B-rep kernel with
  NURBS on wgpu. Not a dependency; read `truck-base` and `truck-topology`
  as a reference for how these decisions look in Rust
- `fornjot` (hannobraun/fornjot) — abandoned Rust B-rep kernel; the author's
  writeups on why mainline was dropped for experiments are worth reading for
  which structural choices didn't hold up
