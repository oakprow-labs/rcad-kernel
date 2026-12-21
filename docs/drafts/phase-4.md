# Draft: phase 4 (construction operations)

> **The first-version tasks (P4-1 to P4-33, and P4-26a) are in plan.md since PR #107,** and
> where the wording differs plan.md holds. The `P4-L*` tasks and the rest are still
> draft.
>
> **Draft, not approved.** Nothing else here is in force until the owner approves
> its text. docs/design.md and docs/plan.md are protected, and this file
> changes neither.

Revised on 2026-12-12 against the code at `c8c4d0b`, the owner's answers of the
same day, and a review of the earlier version. At that commit phases 1 and 2
are done, and phase 3 has tasks 21, 22, 23, 24, 25 and 30.
There are no NURBS surfaces, knot insertion or fitted curves yet.

plan.md says to decompose a phase only once the one before it is done. The
owner asked for this early, so it is written partly against the *specs* of
tasks 23a, 26-29 and 31-33. Section 10 says what to check again before any of
it becomes a task.

Labels are provisional, and become plan numbers on approval:

- `P4-1` to `P4-33`, with `P4-26a`, are the first version. Phase 4 is done when
  they are.
- `P4-L1` to `P4-L16` are later work. Phase 4 does not wait for them.
- `B1`-`B7` (body kind and free halfedges), `T1`-`T3` (tolerance), `G1`-`G11`
  (geometry) and `S1`-`S10` (shared groundwork) are tasks in
  [tracks.md](tracks.md). They are named here by label and by what they do.
  `P5-*` is in [phase-5.md](phase-5.md) and `F*` in
  [phase-features.md](phase-features.md).
- Codes such as `A1`, `B1` and `C11` without the word "task" are the owner's
  answers (design-answers.md). Where one could be taken for a task of
  tracks.md, it is written "answer B1".
- `Q4`, `Q5` and so on are questions in
  [design-changes.md](design-changes.md); `P4-Q1` and so on are this file's own
  (section 13).

## 1. Goal and scope

**Goal.** Build surfaces and bodies from curves: extrude, revolve, ruled, loft
and sweep. The validation case is design.md's: a lofted free-form surface
through spline sections, with G2 continuity, a high-curvature region and a side
that collapses to a point.

**Done means** that the bodies from all five operations pass `validate()` and
the geometric validity check.

**In the first version**
- The curve operations phase 3 deferred: exact conics to splines, reversal,
  joining, knot removal, degree elevation.
- Surfaces: extruded, revolved, ruled, lofted, swept.
- Bodies made from them: solids with planar ends, and sheets.
- Collapsed sides, and the operator that makes a hole through a solid.

**Not in phase 4**
- Booleans, and trimming one face by another (phase 5).
- Recording operations for replay (phase 6). A lofted body does not remember
  its sections.
- Fillets, chamfers, offsets, shelling and draft. The owner agreed to a
  features phase for these, after phase 5 (Q15): see
  [phase-features.md](phase-features.md).

## 2. Decisions already made

These are the owner's answers. Tasks follow them; each still needs its entry in
decisions.md, with the rejected alternative.

| Topic | Decision | Rejected |
|---|---|---|
| Exact shapes (A1) | Extrude: a line gives a `Plane`, a circle a `Cylinder`. Revolve: a line parallel to the axis gives a `Cylinder`, a perpendicular one a `Plane`. Anything else is a spline until the geometry track adds its surface | Always splines, then recognising exact shapes afterwards: this needs guesses within a tolerance, and a box made by extrusion would have spline sides |
| Collapsed side (answer B1) | A marker on a loop corner. Edges, twins and the Euler counts do not change | A flagged edge with a zero-area face; a flagged edge with no twin |
| Creases (answer B2) | Faces and edges are always split at creases. By default the existing angular tolerance means "exactly tangent"; a caller may choose a larger angle | Creased faces, which every later algorithm would have to handle |
| Crates (answer B3) | `construct` builds surfaces, `kernel` builds bodies. Phase 5 adds `intersect` | Everything in `kernel`, where surface code could not be tested without topology. Builders in `fit`, which only builds splines from data |
| Exactness (answer B4) | A loft passes through every section. A sweep meets the caller's `FitTolerance` or fails | Approximating loft sections; a warning flag on a sweep |
| Sections (answer B5) | The caller decides which segments match, by giving equal counts. The kernel only lines up the starts. Other counts are a named error | Guessing the match inside the loft |
| Sweep frame (answer B6) | Rotation-minimising by double reflection, with fixed sampling. Extrusion has a fixed direction. Frenet on request | Frenet by default: undefined where the path has no curvature, and it turns over at inflections |
| Conic parameter (answer B7) | A circle's 3D curve and p-curve are converted together, and both use the spline's parameter, not the angle | Independent parameters for a curve and its p-curve, which PR #11 rejected |
| Sharp section (answer B8) | A flag on an inner section splits the loft there | No flag, so that a corner between sections is smoothed away |
| Sheets | Free halfedges and a body kind come first (B1 to B4), so an open loft is a real sheet | Two-sided sheets |
| Loose edges | Per-entity tolerance comes first (T1, T2) | One tolerance for the whole body |
| Matching helpers (functionality goal) | The loft stays strict. A helper splits sections at the caller's points (P4-12). Automatic matching returns its proposal for inspection (P4-L1) | Automatic matching hidden inside the loft |

**Crease angle.** Tangents meeting at angle `a` are smooth when `a` is strictly
less than the crease angle (`<`), and creased when `a` equals or exceeds it.
That matches `Tolerance::is_parallel`. The function itself cannot be used: it
also accepts angles near 180 degrees, which here are the sharpest creases.

## 3. Findings that shape the tasks

### A spline circle is not parameterised by angle

The earlier draft's tasks 38 and 48 said that a converted circle keeps the
angle as its parameter, and tested it against the analytic circle at equal
parameters. No rational curve can do that.

For one arc of angle `phi`, with weights `1, cos(phi/2), 1` and `t` from 0 to
1, the angle measured from the middle of the arc is

    psi(t) = 2 atan((2t - 1) tan(phi / 4))

This agrees with the angle only at the ends and the middle. For a quarter turn
the difference reaches 0.016 rad (0.92 degrees) near `t = 0.22` and `t = 0.78`:
0.8 mm on a 50 mm radius. The formula was derived here from the arc in
[phase-3.md](phase-3.md), and checked numerically against it.

It follows that:

- Both curves of an edge are converted in one step, from one set of knots and
  weights. On a plane, the p-curve is then exact.
- Tests compare point sets (`|p - centre| = R`), or go through `psi`. They
  never compare the two shapes at equal parameters.
- A spline surface of revolution has the spline's parameter round the axis. It
  cannot match `Cylinder` at equal `(u, v)`.
- The same map holds for an ellipse, with its own parameter angle in place of
  the circle's: an ellipse is an affine image of a circle.

**A case the answers do not cover.** Keeping exact shapes in a revolution puts
a `Cylinder` next to a spline surface, with a circle between them. The cylinder
needs `u` to be the angle, and the spline face needs the spline's parameter. No
single edge parameter makes both p-curves exact, because `psi` is not rational.
An edge between a spline face and a `Plane` is fine: make the edge a spline and
both p-curves are exact. design-changes.md found the same case and asks it as Q4;
section 13 says which tasks it touches.

### The winding check must follow a marker, not skip it

The notes behind answer B1 say that both checks must learn to skip markers. The code in
`crates/topology/src/validate.rs` shows that each needs something different.

- **The winding check must follow the marker.** In `(u, v)` it stands for a real
  segment, the whole length of the collapsed side. `winding` builds a polygon
  from the point where each halfedge starts. A full sphere's loop is one seam
  edge used twice, so it gives two corners: the neighbours before and after the
  lowest one are the same point, `orient2d` is zero, and a correct body gets
  `DegenerateLoop`. The starts of the two markers are the missing corners, and
  with them the loop is a rectangle. A cone's face gives three corners of its
  four, so it gets the right answer today, but by luck.
- **The vertex-fan check passes it by.** `check_fans` goes from a halfedge to its
  twin's `next`, and counts halfedges by origin. A marker stored on a halfedge
  changes none of these, so the check needs no change. The same goes for
  `check_euler_poincare`. Hand-made tests still have to show it: at a cone's apex
  one halfedge starts, and the fan has one step.

design-changes.md 2.10 words the same rule.

### Holes need a new operator sooner than the old draft said

No Euler operator changes the genus (PR #22). The old draft needed one only for
closed sweeps. Two ordinary shapes need it too: an extruded profile with a hole
in it, and any full revolution of a profile that does not touch the axis, such
as a washer. `validate()` already accepts such bodies: it works out the genus
from the counts, and has tests with a torus and a genus of two.

### Neighbouring loft faces can disagree along a shared edge

Two faces beside each other in a loft share an edge that runs across the
sections. Each face interpolates its own boundary. They agree only if:

- the parameters and knots across the sections are computed once for the whole
  loft, not per face; and
- the weights at that boundary agree. A segment with end weights 1 and 2 gives
  a different edge from its neighbour with 1 and 1, though they meet at every
  section.

The first version requires each segment's first and last weights to be equal,
scales them to 1, and refuses other input by name. Lines, converted conics and
splines with equal weights all pass. P4-L2 removes the limit.

### `validate()` does not check geometry

It does not check that a p-curve matches its edge, or that a curve meets its
vertices (PR #14, its edit). It also skips the winding of any loop with a
spline p-curve. Every body task here therefore runs the geometric validity
check (S3), and tests the winding of its caps by an area computed in the
test.

## 4. What the first version does, beside other kernels

The goal is to be at least comparable to other open kernels. The table has one
row per capability. Sources were read on 2026-12-12; only documentation was
used. Where the row says "not documented", the linked page does not mention it,
which is not proof that it is absent.

Sources:
[ThruSections](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset_a_p_i___thru_sections.html),
[MakePipeShell](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset_a_p_i___make_pipe_shell.html),
[MakePrism](https://occt3d.com/dev/doc/refman/html/class_b_rep_prim_a_p_i___make_prism.html),
[MakeRevol](https://occt3d.com/dev/doc/refman/html/class_b_rep_prim_a_p_i___make_revol.html),
[MakeFilling](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset_a_p_i___make_filling.html),
[modelling guide](https://occt3d.com/dev/doc/overview/html/occt_user_guides__modeling_algos.html)
(all OpenCascade, "OCCT" below);
[truck builder](https://docs.rs/truck-modeling/latest/truck_modeling/builder/index.html);
[CadQuery API](https://cadquery.readthedocs.io/en/latest/apireference.html),
which is built on OCCT.

| Capability | Open kernels | First version | Target | Closed by |
|---|---|---|---|---|
| Extrude a profile | OCCT: `MakePrism`, with an option to turn results into simple analytic surfaces. truck: `tsweep` | Exact planes and cylinders, splines otherwise; any direction out of the plane; holes | Same | P4-7, 22, 23 |
| Extrude without limit | OCCT: infinite and semi-infinite | No | No: section 5 | Non-goal |
| Extrude with a taper | OCCT: `MakeDPrism`, as a feature on an existing body | No | Yes | P4-L9 |
| Extrude with a twist | CadQuery: `twistExtrude` | No | Yes | P4-L6 |
| Extrude or revolve up to a face | OCCT: the form features do | No | Yes, after booleans | P4-L14 |
| Revolve | OCCT: 0 to a full turn, reports degenerate edges. truck: `rsweep` | Part and full turns; poles; rings; exact plane, cylinder, cone, sphere, torus | Same | P4-8, 24-27 |
| Ruled loft | OCCT: `ruled` option. truck: `try_wire_homotopy` | Yes | Same | P4-10, 28 |
| Smooth loft | OCCT: "smoothed by approximation", default precision 1e-6 | **Passes through every section**, to rounding | Same | P4-13, 28 |
| Loft from or to a point | OCCT: first or last section may be a vertex | Yes | Same | P4-14, 29 |
| Sections with unequal counts | OCCT: `CheckCompatibility` changes the wires to match. truck: an error, `NotSameNumberOfEdges` | Named error, and a helper that splits at the caller's points | **Automatic matching the caller can inspect and change** | P4-12; P4-L1 |
| Corner at an inner section | OCCT: not documented | **Yes, a flag** | Same | P4-14, 29 |
| Tangent and curvature at a loft's ends | OCCT: not documented for lofts; `MakeFilling` has G1 and G2 constraints | **Yes, with the mismatch measured** | Also taken from a face of a body | P4-15; P4-L13 |
| Loft closed on itself | OCCT: (source to confirm) | No | Yes | P4-L4 |
| Loft profiles with holes | (source to confirm) | No | Yes | P4-L3 |
| Guide curves | OCCT: auxiliary spine, with contact options | No | Sweep with a guide, then a network of curves | P4-L8, P4-L16 |
| Sweep along a smooth path | OCCT: `MakePipeShell`, default tolerances 1e-4 | Yes, to the caller's tolerance or an error | Same | P4-17, 30 |
| Sweep orientation | OCCT: corrected Frenet (default), Frenet, fixed, fixed binormal, support surface, auxiliary spine | Rotation-minimising (default), fixed, Frenet | All of them | P4-16; P4-L8 |
| Corners in a path | OCCT: transformed, right corner, round corner | No | Mitred and rounded | P4-L5, P4-L7 |
| Scale or twist along a path | OCCT: a scaling law | No | Yes | P4-L6 |
| Several profiles along a path | OCCT: yes | No | Yes | P4-L10 |
| Closed path | OCCT: (source to confirm) | No; a circle is a revolution | Yes | P4-L11 |
| Fill a non-planar outline | OCCT: `MakeFilling`, any number of sides, G0 to G2, errors reported | Planar ends only | Three and four sides, then any number | P4-L12, P4-L15 |
| Know which face came from what | OCCT: `Generated`, `FirstShape`, `LastShape` | **Yes, returned with the body** | Same | P4-21 |
| Sheets as results | OCCT and truck: shells | Yes | Same | B1 to B4, P4-21 |

Fornjot is shut down and
[says it never reached its goals](https://github.com/hannobraun/fornjot).
CGAL's polygon and Nef tools are not spline constructions, so they have no row
(source to confirm).

## 5. What is refused, and what closes it

Every refusal is a typed error that names the case.

| Refused | Closed by, or why not |
|---|---|
| Sections with unequal segment counts | P4-12 (the caller's points), P4-L1 (proposed points) |
| A crease left inside a section segment | Stays: the caller lists the corner, or it is split there (answer B2) |
| Sections whose orientation cannot be compared, being at right angles | Use the sections as given: P4-11's option |
| A segment whose end weights differ | P4-L2 |
| A loft that would need a weight of zero or less | Stays: design.md requires positive weights. The caller can refit the sections without weights (task 32) |
| A point as an inner section | Stays: the solid would be pinched to one point, and bodies are manifold |
| A solid whose end section is not planar | P4-L12, then P4-L15. A sheet is allowed now |
| A loft whose last section is its first | P4-L4 |
| Loft sections with holes | P4-L3 |
| Extruding along the profile's own plane | Stays: there is no volume |
| A spline side next to a cylinder, cone, sphere or torus, in a revolution | P4-26a |
| A profile that crosses the revolution axis | Stays: the solid would overlap itself |
| A full turn of a profile touching the axis at one point only | Stays: two cones meeting at a point are not manifold. This is design.md's radial-edge question |
| A revolved body whose profile plane does not hold the axis | P4-L14 |
| A path with a corner | P4-L5 (mitred), P4-L7 (rounded) |
| A path that turns straight back | Stays: there is no mitre plane |
| A closed path | P4-L11 |
| A sweep that folds over, where the path bends more tightly than the profile's half-width | P5-54 (finding crossing faces), then a trim with phase 5's tools, which has no task yet |
| A sweep that misses its tolerance | Stays: the caller gives a larger one or a longer budget |
| Degree above 25 after elevation | Stays: design.md's limit |
| A side longer than the tolerance but within 100 times it | Stays: design.md's guard band. See Q5 |
| Infinite or semi-infinite bodies | Non-goal: every `ParameterRange` is finite. "Through all" is a long enough tool in a boolean |
| Sweeping a shell into several joined solids, as OCCT can | Non-goal while bodies are manifold |

One case is **not** refused, because nothing can detect it yet: a profile that
crosses itself. A simple profile is the caller's responsibility until P5-54
(finding crossing faces and loops). It is recorded in enhancements.md.

## 6. What phase 4 needs first

**From phase 3**

| Needed | Task | Check when it lands |
|---|---|---|
| Public read access to `Line`, `Circle`, `Plane` and `Cylinder` data | 23a | `Circle::frame` and `radius` are `pub(crate)` today, and `Line` has no accessors. `records` will need them public, and so do P4-1 and P4-7 |
| Knot insertion, splitting, restriction | 26 | |
| `NurbsSurface` with its net, weights and knots readable, and built from a net | 27 | The plan does not say this |
| Isocurves, and records for spline shapes | 28 | |
| The curvature measure | 29 | |
| Interpolation of rows of any dimension, including 4D rows of weighted points | 31 | The solver can: `BandedLeastSquares<const K: usize>`. The plan only says "reusable on control-point rows". Raise it with the author of 31 **before** it merges, since otherwise P4-13 is blocked |

**From the tracks.** Task by task below. In short: B1 to B3 (free halfedges and
the operators that know them) before any topology task, and B4 (body kind)
before body tasks; T1 and T2 (tolerance) before bodies; S1 (invert a body), S2
(test builders) and S3 (geometric validity check) before body tests; G5, G6 and
G7 (cone, sphere, torus) for P4-27, and G3 (ellipse) for part of P4-1; and S7, the p-curve fitted at its edge's
parameter (answer C11), which only P4-26a needs.

P4-18 and P4-19 are needed outside phase 4 as well: no sphere or cone *body* can
exist without them, in test builders. They depend on nothing
else here, so they can run before the rest of the phase.

**Two early requests of S1 and S3.** Body inversion (S1) must also turn markers
round, once they exist. P4-18 does that if inversion lands first. The geometric
check (S3) must be written so that P4-19 can add the marker to it.

## 7. Tasks: first version

**These tasks are in plan.md too, and plan.md holds where the wording differs.**

Each is one change of 20-30 minutes to review. "Size uncertain" means it leans
on code that does not exist; expect to split it.

### `nurbs`

- [ ] **P4-1. Conics and lines as splines, with their p-curves.** _Decision._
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

- [ ] **P4-2. Reverse, join, and move the start.**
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

- [ ] **P4-3. Knot removal.** _Decision._
  - Remove a knot up to a given number of times while the change stays within a
    bound. Return how many times it came out, and the bound.
  - **Decision:** how the bound is computed, and for weighted curves, how an
    error on weighted points becomes a distance. Record the rejected one.
  - **Oracles:** a knot just inserted (26) comes out again; the true change,
    measured densely in the test, is within the returned bound.
  - **Boundaries:** a bound just under, at and just over the caller's limit
    (`<=` succeeds).
  _Size uncertain: the weighted case may be its own task._ _Depends on: 26._

- [ ] **P4-4. Degree elevation.** _Decision._
  - Split into Bézier pieces, raise each, then take the added knots out again.
    Each interior knot's multiplicity rises by exactly one.
  - **Decision:** this route. Rejected: a direct formula on the whole curve,
    which is harder to review and gains only speed.
  - **Oracles:** the shape is unchanged at equal parameters; the knots are as
    stated; a polynomial of known degree.
  - **Boundaries:** 24 to 25 succeeds; 25 to 26 is an error.
  _Depends on: 26, P4-3._

- [ ] **P4-5. Creases.** _Decision._
  - Find the breaks of a curve where the two one-sided tangents meet at or above
    the crease angle, and split there. For a surface, the same for its `u` and
    `v` breaks.
  - The angle comes from `atan2` of the cross and dot products, which stays
    accurate near 0 and near 180 degrees.
  - **Decision:** the rule in section 2. Rejected: `Tolerance::is_parallel`,
    which treats a full reversal as parallel.
  - **Limit to record:** only listed breaks are tested. A cusp inside one
    polynomial piece is not found.
  - **Oracles:** polylines with corners of known angle; a circle from P4-1 has
    breaks but no creases.
  - **Boundaries:** just under the angle is smooth; at and just over it is a
    crease; 180 degrees is a crease.
  - Import repair (R5), which the owner has agreed to, will also use this.
  _Depends on: 26, 27 for the surface part._

- [ ] **P4-6. Position and tangent match across a boundary.**
  - The largest gap, and the largest angle between normals, along a shared
    boundary of two surfaces, or the seam of one. It sits beside task 29's
    curvature measure and samples the same way.
  - Where a normal is undefined by task 21's rule, the sample is left out and
    counted in the result.
  - **Oracles:** two halves of a sphere; a plane tangent to a cylinder, then
    tilted by a known angle; two patches moved apart by a known gap.
  _Depends on: 29._

### `construct`

- [ ] **P4-7. The crate, and extruded surfaces.** _Decision._
  - New crate over `numeric`, `geometry`, `nurbs` and `fit`. It never sees
    `topology`. Needs the crate list in design.md changed first.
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

- [ ] **P4-8. Surfaces of revolution.** _Decision._
  - For a curve in a plane through the axis, up to a full turn. A line parallel
    to the axis gives a `Cylinder`, a perpendicular one a `Plane`, anything else
    an exact rational surface. Spline parameters round the axis are P4-1's.
  - The `Plane` is widened past the swept area by the linear tolerance, so that p-curves on its rim stay in its domain.
  - The result says which sides collapse onto the axis.
  - **Decision:** the parameter round the axis. Rejected: the angle, as
    section 3 explains.
  - **Oracles:** radius and height of each point against the profile's, as point
    sets or through `psi`; a half circle gives `|p - centre| = R`; a slanted line
    satisfies the cone's equation.
  - **Boundaries:** angle of a full turn accepted, one ulp more refused; a line
    at the angular tolerance from parallel; a curve wholly on the axis is an
    error; a curve that crosses the axis is an error.
  _Depends on: 27, P4-1, P4-7._

- [ ] **P4-9. Planar profiles.** _Decision._
  - A type for one outer loop and any number of holes, each a closed ring of
    curves in one plane. It finds the plane, splits at creases (P4-5), joins the
    ends, turns loops the right way round, and gives each curve's p-curve on the
    plane.
  - For a spline that p-curve is its control points in the plane's axes, with
    the same weights and knots. The distance between the two is then just the
    distance out of the plane.
  - Orientation is the sign of the enclosed area. An area too small to have a
    sign, relative to the perimeter times the tolerance, is an error.
  - **Decision:** how far out of plane a curve may be (P4-Q4). Rejected:
    the whole linear tolerance, which leaves nothing for later steps.
  - Whether a hole lies inside the outer loop is not checked, for the same
    reason as self-crossing.
  - **Oracles:** areas of a rectangle, circle and ellipse in closed form; the
    p-curve through the plane equals the curve at equal parameters.
  - **Boundaries:** just under, at and just over the planarity limit (`<`);
    clockwise input is reversed.
  _Depends on: P4-1, P4-2, P4-5, P4-7._

- [ ] **P4-10. Compatible sections, and ruled surfaces.** _Decision._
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

- [ ] **P4-11. Lining up sections.** _Decision._
  - Check that all sections have the same number of segments. Turn them the same
    way round. For closed sections, choose the start that gives the least twist:
    among the segment starts, or along the curve when the section is one smooth
    closed segment.
  - An option to use the sections exactly as given (P4-Q5).
  - The result says what was turned and moved, so that the caller can see it.
  - **Decision:** the twist measure and the rule for ties. Rejected: any
    tie-break that depends on rounding.
  - **Oracles:** a section rotated by a known amount comes back; a mirrored one
    is turned; a square turned by 45 degrees has two equal answers and always
    gives the same one.
  - **Boundaries:** counts of `n` and `n + 1` give the named error.
  _Depends on: P4-2, P4-9 for orientation, P4-10._

- [ ] **P4-12. Splitting sections at matching points.** _Decision._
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

- [ ] **P4-13. Lofted surfaces.** _Decision._
  - Interpolate compatible sections across `v`, in weighted coordinates, with
    the degree `min(3, sections - 1)` unless the caller chooses. Every section
    is a curve of the result, to rounding. The first and last rows of control
    points are the end sections, copied.
  - The parameters and knots across sections are computed once for all segments
    (section 3), using `fit`'s `Parameterization`, which defaults to centripetal.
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

- [ ] **P4-14. Sharp sections, and ends at a point.**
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

- [ ] **P4-15. Tangent and curvature at a loft's ends.**
  - Prescribe the first and second `v` derivatives at the first and last
    section, through task 31's end constraints with the weight's derivatives set
    to zero. A helper takes them from a neighbouring surface.
  - **Oracles:** the derivatives at the ends are the ones given; a loft beside a
    sphere or cylinder has position, tangent and curvature mismatches measured
    by P4-6 and 29, which share no code with it.
  - **Boundaries:** a tangent of zero length is an error; the fewest sections
    each constraint allows, and one fewer.
  - The measured bounds go to the owner before design.md states one
    (P4-Q7).
  _Depends on: 29, 31, P4-6, P4-13._

- [ ] **P4-16. Frames along a path.** _Decision._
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

- [ ] **P4-17. Swept surfaces to a tolerance.** _Decision._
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

- [ ] **P4-18. The collapsed-side marker.** _Decisions._
  - An optional field on `HalfEdge`: the loop's path in `(u, v)` along the
    collapsed side just before that halfedge starts. It is a p-curve and a flag
    for which way the loop runs along it. `Corner::Before` already names the
    place; it stores nothing itself. Tessellation follows this path at a pole
    (P7-21 to P7-23), so its documentation must say which end is first.
  - A setter and a remover on `Body`, like `set_face_sense`. A body without
    markers is unchanged.
  - An Euler operator that would attach at, remove, or move to another surface a
    marked corner is refused with a typed error. The caller takes the marker off
    first.
  - Inverting a body moves each marker to the halfedge that now starts at its
    corner, and flips the flag.
  - **Decisions:** data on a halfedge, not an entity, so no stable ID and no
    change to the counts. Rejected: an entity; and the options in section 2. Also: refusing at a marked corner.
    Rejected: choosing a side to keep it on, which needs geometry.
  - **Oracles:** the counts by hand: a cone has `V=2, E=2, F=2` and a sphere
    `V=2, E=1, F=1`, and both give 0; each operator at a marked corner leaves the
    body as it was; inverting twice gives the original.
  - Changes the public API of `topology`: flag it.
  _Depends on: B1, B2, B3 (free halfedges, and the operators that know them),
  S1 (invert a body)._

- [ ] **P4-19. Markers in the checks and records.** _Decision._
  - The winding check follows the marker: its start in `(u, v)` is one more
    corner of the polygon, and its p-curve must be a `Line2`, like the rest, for
    the loop to be judged.
  - The vertex-fan, edge, loop and Euler checks pass it by and are not changed.
    Tests show why that is right (section 3).
  - The geometric check confirms that the path starts and ends where its
    neighbours do, and that the surface stays within the vertex's tolerance of
    the vertex all along it.
  - A record field, left out when there is no marker, as `same_sense` is. Existing
    JSON keeps its bytes.
  - **Decision:** what counts as collapsed (Q5). Rejected: any short
    side, which hides real edges.
  - **Oracles:** hand-built cone and sphere pass; the sphere without its markers
    is `DegenerateLoop`; each is `WrongLoopWinding` when its sense is flipped
    alone; the fan and Euler checks pass on both with no change to their code.
  - **Boundaries:** a surface point just under, at and just over the tolerance
    from the vertex (`<`); a path end one step away from its neighbour's.
  _Depends on: S3 (geometric validity check), T1, T2 (vertex tolerance and
  checking with mixed tolerances), P4-18._

- [ ] **P4-20. A hole through a solid: the genus operator.** _Decision._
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

- [ ] **P4-21. The crate, and a builder for layered bodies.** _Decision._
  - In `kernel`, which S0 creates, over `topology`, `construct` and what they
    use.
  - One routine makes every extruded, lofted and swept body: rings of `n` edges,
    stacked in layers, with side faces between them and a cap at each end, all
    through Euler operators. The geometry is given to it. Without caps it makes a
    sheet with free edges.
  - It returns the body and its account (P6-1, phase-6.md section 7): the cap at
    each end, the side face and edges for each segment and layer, and the edge and
    vertices at each profile point.
  - A ring of one closed edge gives a seam.
  - **Decision:** one routine. Rejected: one per operation, which repeats the
    part that is easiest to get wrong.
  - **Oracles:** counts for `n` segments and `m` layers, by formula; a box and a
    cylinder have the counts of tasks 12 and 13 (8, 12, 6 and 2, 3, 3);
    `validate()`; the geometric check; a sheet has exactly the expected free
    halfedges.
  - **Boundaries:** one, two and three segments; one and two layers.
  _Size uncertain._ _Depends on: S0 (the crate), 28, B4 (body kind), T1, T2 (tolerance), S1
  (invert a body), S2 (test builders), S3 (geometric validity check), P6-1 (the account)._

- [ ] **P4-22. Extruded bodies.**
  - A profile without holes and a vector, as a solid or a sheet. Direction may
    be at an angle to the plane. `same_sense` is set so that normals point out.
  - **Oracles:** a rectangle gives six `Plane` faces and the box of task 12; a
    circle the cylinder of task 13; the volume, integrated in the test, is the
    area times the height, for a spline profile too.
  - **Boundaries:** a height at the linear tolerance; both signs of the
    direction; a direction in the plane is an error.
  _Depends on: P4-7, P4-9, P4-21._

- [ ] **P4-23. Profiles with holes.**
  - Each hole becomes a tunnel through P4-20. It is written in the layered
    builder, so that sweeps get it too.
  - **Oracles:** a plate with `k` holes has genus `k` from its counts; the
    volume; the walls of a round hole are `Cylinder` faces with `same_sense`
    false.
  - **Boundaries:** one and two holes.
  _Depends on: P4-20, P4-22._

- [ ] **P4-24. Revolved bodies: part turns, and solids on the axis.**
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

- [ ] **P4-25. Rings.**
  - A full turn of a profile clear of the axis, which has genus 1.
  - **Oracles:** a washer has two `Plane` and two `Cylinder` faces, with
    `V=4, E=6, F=4, L=6`; a spline profile of one closed segment gives
    `V=1, E=2, F=1`; volume by Pappus.
  _Depends on: P4-20, P4-24._

- [ ] **P4-26. Revolved bodies with spline sides, and poles.**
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

- [ ] **P4-26a. A spline side next to a cylinder.** _Decision; waits for Q4._
  - The shared edge stays an exact `Circle`, with the angle as its parameter. The
    p-curve on the spline side is fitted to P4-1's inverse angle map, which is
    smooth and known, so no search is needed. The fit aims far inside the linear
    tolerance, and the error is held as the edge's tolerance when it is not.
  - The same holds for a spline side next to a `Cone`, `Sphere` or `Torus`.
  - **Decision:** Q4's, with the alternative it rejects.
  - **Oracles:** a cylinder with a domed spline end passes the geometric check at
    the default tolerance; the fitted path, through the surface, against the
    circle at equal angles, sampled far more densely than the fit.
  - **Boundaries:** a fit just under, at and just over the bound it was given
    (`<=`, as a fit); part turns and full turns.
  _Depends on: S7 (p-curve fitted at its edge's parameter, answer C11), T1, T2
  (edge tolerance), P4-26._

- [ ] **P4-27. Cones, spheres and tori from revolution.**
  - A slanted line gives a `Cone`, an arc centred on the axis a `Sphere`, another
    arc in the axis plane a `Torus`. These replace the splines P4-8 gave.
  - **Oracles:** each surface's own equation; counts equal P4-26's for the same
    profile; P4-8's spline surface as a point set.
  - **Boundaries:** an arc centre just under, at and just over the linear
    tolerance from the axis; a torus whose tube and ring radii are equal is an
    error (Q11).
  - May be two tasks: `Cone`, then `Sphere` and `Torus`.
  _Depends on: G5, G6, G7 (cone, sphere, torus), P4-19, P4-25, P4-26._

- [ ] **P4-28. Lofted and ruled bodies.**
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

- [ ] **P4-29. Lofted bodies with sharp sections and point ends.**
  - A sharp section is an extra layer. A point end has one vertex, no cap, and a
    marker on each side face.
  - **Oracles:** a square and a point give a pyramid's counts and volume; a
    circle and a point the cone's `V=2, E=2, F=2`; with one sharp section the face
    count doubles.
  - **Boundaries:** points at both ends, with one section and with two between.
  _Depends on: P4-14, P4-19, P4-28._

- [ ] **P4-30. Swept bodies.**
  - A profile with any holes along an open smooth path, as a solid or sheet. The
    profile is given in place, at the path's start, or relative to its frame.
  - The edges come from the stored surface, so a sweep's error never opens a gap.
  - **Oracles:** a quarter-circle path against P4-24's part turn, as a point set;
    a pipe with a hole has genus 1; a helix passes the checks; the volume equals
    the area times the path's length when the path runs through the profile's
    centroid, within the tolerance times the surface area.
  _Depends on: P4-17, P4-23._

### End of the phase

- [ ] **P4-33. Hard inputs, and the validation case.**
  - design.md's case: a loft through spline sections, meeting a neighbour with
    G2, with a region of high curvature and an end that collapses. At least one
    section is fitted from dense points with task 32, as design.md asks.
  - A corpus with its current answers recorded, as in task 14b: nearly equal
    knots, nearly coincident sections, sections a tolerance apart, a circle
    lofted to an ellipse-like section at another speed, a profile on the axis,
    weights far apart, models far from the origin.
  _Depends on: P4-12, P4-15, P4-29, P4-30._

## 8. Order, and what can run in parallel

| Wave | Tasks | Waits for |
|---|---|---|
| 1 | P4-1, 2, 3, 5, 6, 18, 20, 21 | Phase 3: 23a, 26-29. Tracks: B1-B4, T1, T2, S1-S3 (inversion, builders, check) |
| 2 | P4-4, 7, 19 | 3; 1; 18 |
| 3 | P4-8, 9, 10, 16 | 1, 7; 1, 2, 5, 7; 4, 7; 5, 7 |
| 4 | P4-11, 13, 22, 24 | 2, 9, 10; 10 and phase 3's 31; 7, 9, 21; 8, 9, 21 |
| 5 | P4-12, 14, 15, 17, 23, 25, 26, 28 | 11; 13; 6, 13; 13, 16; 20, 22; 20, 24; 19, 24; 11, 13, 21 |
| 6 | P4-26a, 27, 29, 30 | 26, S7 and Q4; 25, 26 and G5-G7; 14, 19, 28; 17, 23 |
| 7 | P4-33 | 12, 15, 29, 30 |

- Three lines are independent until wave 4: curve and surface work, the
  topology work (P4-18 to 20), and the body builder (P4-21). One person or
  session can hold each.
- The shortest route to something useful is P4-1, 2 and 5, then 7, 9, 21 and 22:
  extruded solids.
- Three open PRs at a time is the real limit. Wave 5 has eight tasks.
- A breaker pass, as plan.md describes, follows waves 2 (markers, the genus
  operator, knot removal), 4, 5 and 6.

## 9. Later tasks

Not needed for phase 4 to finish. They are sketches: size them when they are next.

- **P4-L1. Automatic matching of sections.** Proposes P4-12's list of points for
  sections with unequal counts, by pairing corners in order round each section
  at the least total cost, with lengths taken relative to each section. It
  returns the list and each pair's cost, and builds nothing: the caller
  inspects it, changes it, and passes it to P4-12.
  **Oracle:** sections made from one another by a known turn, scale and added
  corners, where the true match is known. Moving the start of a section moves
  the answer with it and changes nothing else. A tie gives the same answer every
  time and is reported. The proposal passed on unchanged gives the same body as
  the true list typed by hand. _Depends on: P4-12._
- **P4-L2. Segments with unequal end weights.** A rational change of parameter
  that makes both end weights 1 and keeps the shape. **Oracle:** the same points
  through the known map. _Depends on: P4-10._
- **P4-L3. Lofts with holes.** Holes match in the caller's order, then as
  P4-11. **Oracle:** a tapered tube's volume. _Depends on: P4-23, P4-28._
- **P4-L4. Closed lofts.** The last section is the first, smooth there, genus 1.
  **Oracle:** sections cut from a torus. _Depends on: P4-20, P4-28._
- **P4-L5. Mitred corners in a path.** One sweep per smooth piece, meeting on
  the plane that halves the corner. **Oracle:** a square frame's volume; just
  under and at the crease angle. _Depends on: P4-5, P4-30._
- **P4-L6. Twist and scale along a path.** Gives twisted extrusion. **Oracle:** a
  square turned at a constant rate keeps its area at every height. _Depends on:
  P4-30._
- **P4-L7. Rounded corners in a path.** The profile turns about the corner's
  axis between two pieces. **Oracle:** the corner piece is P4-24's part turn.
  _Depends on: P4-24, P4-L5._
- **P4-L8. Sweeps guided by a second curve or by a surface's normals.**
  **Oracle:** a path with a parallel guide gives a fixed direction. _Depends on:
  P4-17._
- **P4-L9. Tapered extrusion.** Planar and conical sides for profiles of lines
  and arcs, refused where a side would vanish. **Oracle:** a frustum's volume and
  side angles. _Depends on: G5 (cone), P4-22._
- **P4-L10. Several profiles along a path.** **Oracle:** equal profiles give
  P4-30. _Depends on: P4-11, P4-30._
- **P4-L11. Closed paths.** On a plane path the frame comes back to its start.
  In space it generally does not, and the difference is spread along the path;
  that is a decision. **Oracle:** a circle gives P4-25's ring. _Depends on:
  P4-20, P4-30._
- **P4-L12. Patches through three or four boundary curves,** which also close a
  solid with non-planar ends. **Oracle:** the boundaries are met; four curves
  cut from a ruled surface give it back. _Depends on: P4-10, P4-28._
- **P4-L13. Lofts that start from a face of a body,** with its tangent and
  curvature. The result is joined to the body. **Oracle:** P4-15's measures
  across the new edges. _Depends on: P4-15, P5-7 (sewing two free
  edges) or what replaces it._
- **P4-L14. Extents and placement after booleans.** Two tasks: extrude and
  revolve up to a face (_depends on P5-42, the boolean of the first version_); and revolve a profile
  whose plane does not hold the axis (_depends on P4-26_). **Oracle:** a block
  cut to a known plane; an oblique ring segment's volume.
- **P4-L15. Patches with any number of sides,** with tangent and curvature
  constraints and reported errors. This is research first: it needs its own
  brief. _Depends on: P4-L12._
- **P4-L16. Surfaces through a network of curves.** **Oracle:** every curve of a
  network cut from a known surface is met. _Depends on: P4-13, P4-L12._

## 10. What to check again when phase 3 is done

- **Sizes.** Least certain: P4-3, P4-4 (numerics), P4-13 (the shape of 31),
  P4-17 (the loop), P4-21, P4-24 (operator sequences).
- **Dependencies on specs, not code.** 23a's accessors; 26's split and
  restriction; 27's access to the net; 28's isocurves and records; 29's sampling,
  which P4-6 copies; 31's rows and constraints; 32's stopping rules, which P4-17
  copies.
- **The tracks.** How B1 names a free halfedge and B3 lets operators make one
  decides P4-18, 20 and 21. How T1 stores a vertex's tolerance decides P4-19.
  If G5 to G7 have landed first, fold P4-27 into P4-8 and P4-24 instead of
  making splines and replacing them.
- **Numbers.** The bounds in P4-3, P4-10, P4-13 and P4-15 were not measured.
- **The wave table,** once the above is known.

## 11. Research

Only *The NURBS Book* is named in design.md. Its chapters below are from memory:
confirm them before citing one. The one other checked source is marked.

- **Piegl and Tiller, *The NURBS Book*.** Knot removal and degree elevation
  (ch. 5), circles (ch. 7), ruled surfaces and revolution (ch. 8), interpolation
  (ch. 9), skinning and sweeping (ch. 10).
- **Wang, Jüttler, Zheng and Liu, "Computation of Rotation Minimizing Frames",
  ACM Transactions on Graphics 27(1), 2008.** Abstract
  [read](https://www.microsoft.com/en-us/research/?p=344486): the double
  reflection method has a fourth-order global error, against second order for the
  projection and rotation methods. The paper itself was not opened. The earlier
  draft named the fourth author wrongly, as Joshi.
- **To open before use** (source to confirm): Tiller 1992, and Eck and
  Hadenfeld 1995, on knot removal; Prautzsch 1984 on elevation; Woodward 1988 on
  skinning; Klok 1986 and Bloomenthal 1990 on frames.
- **Mäntylä 1988,** named in design.md, for the operator in P4-20.

Dropped: the claim that Parasolid splits faces at tangent breaks, for which no
source was found; and approximate skinning, which answer B4 rules out.

## 12. Risks

- **P4-R1. The crease default is close to rounding.** A direction between control
  points 1 mm apart, at 100 m from the origin, is only good to about 1e-11 rad,
  which is the default angle. A smooth join far from the origin may be split. The
  result is valid but has more faces. P4-33 has the case.
- **P4-R2. Non-positive weights.** A loft between sections with very different
  weights fails. If that is common, refitting the sections is the answer, not
  clamping.
- **P4-R3. Nearly equal knots.** A bad limit in P4-10 either merges real knots or
  leaves a nearly singular system.
- **P4-R4. Sections at different speeds.** A circle and another closed curve with
  equal counts can still twist between matched points. P4-12 gives the caller
  more points to pin.
- **P4-R5. Many sections of high degree.** Their knots add up, so surfaces grow.
  Measure in P4-13 before setting a limit.
- **P4-R6. Frame error is not in the sweep's tolerance.** The tolerance is measured
  against the sampled frames. P4-16 must show that their own error is far
  smaller.

## 13. Questions for the owner

Each has a recommendation, which the tasks above assume. They are questions,
not decisions.

**Shared with [design-changes.md](design-changes.md),** under that file's
numbers. The options are there; this is what each means for phase 4.

- **Q4. Edges shared by an analytic and a spline face.** We agree: the answers
  A1 and B7 together need a fitted p-curve in phase 4. **Recommended there
  and here:** keep the analytic circle and fit the p-curve on the spline side.
  - **Needs it:** P4-26a only, which then depends on S7, the shared p-curve
    fitting task (answer C11), and on T1 and T2 for the edge's tolerance.
  - **Can avoid it:** every other task. Extrusions, lofts and sweeps have exact
    p-curves throughout, and so do revolutions whose sides are all analytic, or
    all splines and planes.
  - If the answer is the alternative, making the whole revolution splines,
    P4-26a becomes a few lines in P4-26 and neither dependency is needed.
- **Q5. When a side counts as collapsed.** **Recommended:** when all of it is
  strictly within the linear tolerance of one vertex; between that and 100 times
  it, construction refuses. _Used by P4-8, 14, 19, 24, 26 and 31._
- **Q10. What validity must cover.** A winding check for spline loops and a
  check on the sign of the volume, in the shared groundwork (S8 and S9). Phase 4
  wants both:
  the caps of P4-22 to P4-30 have spline p-curves, and nothing checks their
  winding today. Tests here work it out themselves meanwhile.
- **Q11. Limits of the first cone and torus.** P4-27 follows it (G5, G7).
- **Q15. Fillets, chamfers, offsets, shelling and draft.** Answered by the
  owner: agreed, a features phase after phase 5. Not in phase 4: it is
  [phase-features.md](phase-features.md). P4-L9 (tapered extrusion) is the only
  part this file covers.

**Phase 4's own**

- **P4-Q1. What a marker stores.** **Recommended:** the path as a p-curve, as
  design-changes.md 2.10 words it, with a flag for the direction the loop runs
  along it, so that inverting a body needs no new curve. Alternative: only a
  flag, since the path runs straight between its neighbours' ends on every
  surface we plan. It is smaller, but every reader must rebuild the path.
- **P4-Q3. A crease angle above the default.** The faces may then hold creases
  below that angle, so "every face is smooth" is true only at the default.
  **Recommended:** allow it, do not store the angle in the body, and have later
  operations that need smooth faces check for themselves.
- **P4-Q4. How flat a planar end must be.** **Recommended:** strictly within a
  tenth of the linear tolerance, as a named constant.
- **P4-Q5. Using sections as given.** Answer B5 has the kernel line up
  the starts. A caller who wants a twisted loft then cannot have one.
  **Recommended:** an option to use the sections as given, off by default.
- **P4-Q6. A sweep along one `Line` or `Circle`.** **Recommended:** leave it a
  sweep, with spline sides, and point to extrude and revolve in its
  documentation. It keeps one path through the code, and keeps P4-17's oracles
  independent. Alternative: hand over, for exact results.
- **P4-Q7. The G2 bound that design.md will state.** **Recommended:** decide
  after P4-15 has measured it, not now.
- **P4-Q8. Ruled surfaces between coplanar lines.** design-changes.md 2.11 says
  "the rule is the type", but the answer to A1 covers only extrude and revolve.
  **Recommended:** a spline always for lofts and ruled surfaces, as their type
  would otherwise depend on a planarity test.

## 14. Changes this needs in design.md

The wording is in [design-changes.md](design-changes.md). Phase 4 needs these
items approved:

- 2.1 and 2.11: the phase, and its choices;
- 2.5 and 2.6: free halfedges and body kind, and the operators for a handle and
  for inverting;
- 2.7: the geometric validity check;
- 2.10: the marker;
- 2.14: the crates;
- 3.2: the helpers for matching sections.

Two other documents are out of date. enhancements.md says that phase 3 brings
segment intersection; plan.md has no such task, and phase 5 does. plan.md's
"Deferred, with reasons" lists collapsed boundaries and creases as owner
decisions, which are now made.

## 15. Review findings, and the old task numbers

| Finding | What was done |
|---|---|
| Review finding N1: spline conics are not parameterised by angle | Fixed: section 3, P4-1, P4-8. Found the mixed-edge case as well |
| `Corner` stores nothing | Fixed: P4-18 adds a field |
| Surface flips have no purpose now that faces have a sense | Removed: P4-2 reverses curves only |
| Winding and fans with markers | Fixed: section 3, P4-19 |
| When a side is collapsed | Proposed: Q5 |
| Sheets had no representation | B1 to B4 come first |
| Planarity used the whole tolerance | Fixed: P4-9, P4-Q4 |
| No task for a spline's p-curve on a plane | Fixed: P4-1 and P4-9 |
| Crease at an inner section | Fixed: P4-14 and P4-29 |
| Neighbouring faces along a shared edge | Fixed: P4-13, and end weights added |
| Genus for closed lofts | Fixed: P4-L4; holes and rings added too |
| Extruding in the profile's plane called valid | Fixed: an error |
| Knot range in compatibility | Fixed: P4-10 |
| Dense point input | Fixed: P4-33 |
| G2 bounds not stated | Open: P4-Q7, after measuring |
| Self-crossing profiles | Not fixed, as answered: the caller's job until phase 5 |
| Winding of caps with spline p-curves is unchecked by `validate()` | Not fixed here: tests check it. The limit stays in enhancements.md |

| Old | New | Old | New |
|---|---|---|---|
| 38 | P4-1 | 51 | P4-16 |
| 39, 42 | P4-2 | 52 | P4-17 |
| 40 | P4-3 | 53 | P4-L5 |
| 41 | P4-4 | 54, 55 | P4-18, P4-19 |
| 43 | P4-5 | 56 | P4-20 |
| 44 | P4-6 | 57 | P4-21 |
| 45 | P4-10 | 58 | P4-9 |
| 46 | P4-11 | 59 | P4-28, P4-29 |
| 47 | P4-7, P4-10 | 60 | P4-22 to P4-27 |
| 48 | P4-8 | 61 | P4-30, P4-L11 |
| 49 | P4-13, P4-14 | 62 | P4-33 |
| 50 | P4-15 | | |
