# Features phase — chamfers, fillets, offsets, shelling and draft (proposed plan section)

> **Draft. Not approved.** docs/plan.md and docs/design.md change only when the
> owner approves the text (section 14 has the exact wording). The owner has
> agreed to a phase for five operations: fillets, chamfers, offsets, shelling
> and draft. Everything in section 9 is a proposal beyond that.

Written on 2026-12-12 against `c8c4d0b`. Phase 4's
first-version tasks and part of the tracks are in plan.md (PRs #105 and #107), but
only S0 is built. So this plans on top of text, not code.

> **Every task here is provisional.** plan.md says to decompose a phase only
> once the one before it is done. Section 11 says what to recheck then.

**Labels.**
- `F1` to `F30` are the first version, `F-L*` are later, and `F-P*` are the
  proposals of section 9. They are provisional, not plan numbers.
- `B*`, `T*`, `G*`, `S*`, `V*`, `R*`, `M*` (mass
  properties) and `N*` (queries) are [tracks.md](tracks.md)'s. `P4-*` is
  [phase-4.md](phase-4.md), `P5-*` is [phase-5.md](phase-5.md).
- Where two drafts could claim a task, the owner is the one in tracks.md's
  table, section 1. Nothing it owns is defined again here.
- `Q1` to `Q17` are [design-changes.md](design-changes.md)'s questions, and
  `TR-*` are tracks.md's. This file's own are `F-QA` onward.

Contents:
1. [Goal and scope](#1-goal-and-scope)
2. [Two ways to change a body](#2-two-ways-to-change-a-body)
3. [How each operation works](#3-how-each-operation-works)
4. [When it doesn't fit: rules and errors](#4-when-it-doesnt-fit-rules-and-errors)
5. [What it needs from other work](#5-what-it-needs-from-other-work)
6. [Stable IDs](#6-stable-ids)
7. [Oracles](#7-oracles)
8. [Tasks and waves](#8-tasks-and-waves)
9. [Proposals beyond the five](#9-proposals-beyond-the-five)
10. [How this compares with other kernels](#10-how-this-compares-with-other-kernels)
11. [What to recheck, and risks](#11-what-to-recheck-and-risks)
12. [Questions for the owner](#12-questions-for-the-owner)
13. [Contradictions and gaps found](#13-contradictions-and-gaps-found)
14. [Wording for design.md and plan.md](#14-wording-for-designmd-and-planmd)

## 1. Goal and scope

**Goal.** Change an existing solid the way a mechanical designer does: bevel and
round its edges, move its faces, hollow it out, and taper it for a mould. Each
operation returns a body that passes `validate()` and the geometric validity
check (S3), or a typed error. The operand is never left half changed.

**Why here in the order.** The operations need phase 5's curve splitting,
surface intersection and, above all, its check for faces that cross. The feature
tree (phase 6) should have real features to replay. So: after phase 5, before
phase 6.

**First version** (stages 0 to 5)

| Operation | Covers |
|---|---|
| Chamfer | Edges between planes, and circular edges where a plane or coaxial surface meets a cylinder. One distance, two distances, or distance and angle |
| Fillet | Constant radius, on the same edges, convex and concave. Corners where three edges meet, with equal radii |
| Offset | One, some or all faces of bodies made of planes, cylinders, cones, spheres and tori |
| Draft | Planar faces, and cylinders and cones whose axis is the pull direction |
| Shell | One thickness, inward or outward, with one or more faces open, or none |

**Later** (`F-L*`): faces that disappear, blends that run over other edges,
harder corners, edges between surfaces with no exact blend, variable radius, and
spline faces.

**Left out on purpose**

| Left out | Why |
|---|---|
| Results that touch themselves, such as a wall thinned to nothing | Bodies are manifold. The same non-goal as phase 5's `NonManifoldResult` |
| Choosing edges by rule ("all convex edges") | Belongs to the caller. The kernel answers the questions that such a rule asks (F3) |
| Remembering a feature so that it can be changed later | Phase 6. Here the result is a body and an account of what changed |
| Removing an existing fillet or hole from an imported body | Direct modelling, a non-goal in design.md. F29 removes a blend face only as a step inside an offset. See F-QD |
| Chamfers and fillets on a 2D profile | A profile is a list of curves, and the caller can put an arc in it. design.md leaves sketches out |
| An approximate result when the exact one fails | Never. A result that misses its tolerance is an error |

## 2. Two ways to change a body

All five operations are one of two changes. This sets the order of the tasks.

### Replace an edge by a face (chamfer, fillet)

The faces on either side keep their surfaces and lose a strip along the edge. A
new face goes in the gap.

**The two contact curves are computed first, and never found by intersecting the
new face with the old ones.** A fillet is tangent to both neighbours. Near the
contact, the gap between a surface and a tangent ball of radius `r` grows only
as `x²/2r`. With `r = 10` mm and a tolerance of 1e-5 mm, every point within
`√(2r·tol) ≈ 0.014` mm of the true contact is "on both surfaces". That is over
1000 tolerances of doubt. The rolling ball gives the same curve in closed form.

**It is done with Euler operators alone.** For an edge `e` between faces `A` and
`B`, with three edges at each end:

1. split the four neighbouring edges where the contact curves reach them (P5-5);
2. add the contact curve to `A` and to `B` (MEF), which cuts off two strips;
3. add the new face's end curve to each end face (MEF), which cuts off two
   corners;
4. remove `e`, the two stubs on `A`, then the two on `B` (KEF and KEV). What is
   left is one face, and it gets the new surface.

Counted through: `V + 2`, `E + 3`, `F + 1`. One edge of a box gives `10 − 15 + 7
= 2`, as it must. No free halfedges and no sewing are needed.

**Convex and concave are the same.** A concave fillet adds material, so in step
3 the end curve lies outside the end face and not inside it. The operators don't
look at geometry, so the sequence is unchanged. The end face's plane only has to
cover more ground.

**Rejected: subtract or add a wedge with a boolean.** The wedge would share two
faces with the body and touch it tangentially along both contact curves. Those
are the hardest cases that phase 5 has, and here the answer is already known.

### Give faces new surfaces (offset, draft, the inside of a shell)

Faces move, the topology stays, and each edge and vertex is worked out again
from the surfaces that meet there. There are three kinds of edge, and each has
its own rule:

| Edge | New curve |
|---|---|
| **Sharp**: its faces meet at an angle | The intersection of the two new surfaces, on the branch nearest the old edge |
| **Smooth**: its faces are tangent | The old curve, moved with the faces. Intersecting two tangent surfaces has the same 0.014 mm problem as above |
| **Seam**: one face on both sides | The line at the same `u` on the new surface |

**Offsets keep (u, v).** If each analytic surface's frame is moved the right
way, the offset of the point at `(u, v)` is the new surface's point at `(u, v)`:

| Surface | Offset by `d` along the normal |
|---|---|
| Plane | Origin moved by `d` along the normal |
| Cylinder, sphere | Radius `r + d` |
| Torus | Tube radius `r + d`, same ring |
| Cone, half-angle `φ` | Radius `+ d·cos φ`, origin moved along the axis by `−d·sin φ` |
| Spline | No exact form in general: fitted (F-L10) |

So the p-curves of smooth edges and seams don't change at all. (Derived here.)

**Extending a neighbour** means a surface with a larger domain and the same
parameters. An analytic surface extends freely: a cylinder to any length, a cone
up to its apex, an angle up to a full turn. A spline has no natural extension,
so it is an error until F-L11.

**Rejected: rebuild the body by intersecting every new surface with every
other.** It handles every change of topology, but throws away what is known, and
is a second boolean to harden. F-L1 handles the changes that matter one at a
time.

### What the owner's five share

| | Contact curves | New surfaces for old faces | Offset surface | Curve on face checks | Faces that cross |
|---|---|---|---|---|---|
| Chamfer | yes | | | yes | yes |
| Fillet | yes | | yes: the ball's centre runs where the two offset surfaces meet | yes | yes |
| Offset | | yes | yes | | yes |
| Draft | | yes | | | yes |
| Shell | | yes | yes | at the opening | yes |

Chamfer and fillet form one lane, and offset, draft and shell another. The lanes
can run in parallel after stage 0. The notes proposed one line: chamfer and
draft, then offset, shell, and fillets last. I'd change that: fillets share
nearly all of their work with chamfers, and they are used the most.

## 3. How each operation works

### Chamfer

**Input:** edges; and for each, one distance, two distances, or a distance and
an angle. For two distances, the caller says which face the first is on.

**The distance** is measured in the face, from the edge to the contact curve: on
a plane, perpendicular to the edge; on a cylinder or cone, along the surface.

| Edge | Contact curves | New face |
|---|---|---|
| Straight, between two planes | Two lines | `Plane` |
| Circle between a plane and a cylinder square to it | Two circles on one axis | `Cone` |
| Circle between any two surfaces of revolution on one axis | Two circles on one axis | `Cone`, or a `Plane` or `Cylinder` where the circles have the same height or radius |
| Straight, between a plane and a cylinder along its axis | Two lines | `Plane` |
| Anything else | Not a line or circle | Ruled spline (P4-10's surface): F-L7 |

**Ends.** The new face runs on to the end face and is cut there. For a plane,
the end curve is where two planes meet. An end face that is a cylinder gives an
ellipse (P5-13).

**Corners.** At a corner with three planes:
- *Two edges chamfered:* the two new planes meet in a line. No extra face.
- *Three edges chamfered:* the three new planes meet in one point. For a box
  with equal distances `d`, that point is `d/2` in from each face. No extra
  face.
- The other common form cuts the corner off with a small triangle. It is an
  option for later (F-L4).

### Fillet

**Definition.** A ball of radius `r` rolls along the edge and touches both
faces. Its centre follows the curve where the two faces, offset by `r`, meet.
The new face is the part of the ball's envelope between the two contacts. On a
convex edge the ball is inside the material, and on a concave one outside.

**The centre curve decides the surface:**

| Centre curve | New face | Which edges |
|---|---|---|
| Line | `Cylinder` of radius `r` | Two planes; a plane and a cylinder along its axis; two parallel cylinders |
| Circle | `Torus` with tube radius `r` | A plane and a cylinder square to it; any two surfaces of revolution on one axis |
| One point | `Sphere` of radius `r` | A corner where three planes meet, with equal radii |
| Anything else | No exact form: fitted (F-L7) | A plane cutting a cylinder at an angle (the centre curve is an ellipse); two cylinders that cross |

**Setback.** Between two planes with an angle `θ` through the material, each
contact line is `s = r·cot(θ/2)` from the edge. It is computed from dot
products, as `r·√((1 + cos θ)/(1 − cos θ))`, so that a square edge gives `s = r`
exactly.

**Round edges and the torus limit.** Take a shaft of radius `R` with its rim
rounded by `r`.
- The ball's centre runs on a circle of radius `R − r`. That is the torus's ring
  radius, and its tube radius is `r`.
- For `r ≥ R/2` the tube is at least as large as the ring, so the whole torus
  would touch or cross itself. G7 refuses that, as Q11 recommends.
- But the rounded rim uses only the outer quarter, which is perfectly good. A 3
  mm round on a 10 mm pin is an everyday shape.
- So this phase needs a torus that allows it when its `v` domain stays on the
  outer part (F19).
- A boss on a plate (`R + r`) and the rim of a hole (`R + r`) never reach it.
  The bottom of a blind hole (`R − r`) does.

**Corners,** where three planes meet:
- *Three edges, equal radii, all convex or all concave:* a `Sphere`, whose patch
  is bounded by three arcs of great circles. It touches each plane at one point.
- *Two edges, equal radii:* the two cylinders' axes lie in one plane and cross,
  so they meet along part of an ellipse. No extra face. On each cylinder its
  p-curve is fitted (C1).
- *Other corners:* F-L3 and F-L4.

**Smooth chains.** A fillet runs on through edges that meet smoothly, such as
the line-arc-line rim of a slot. Cylinders and tori meet along the arc that the
ball makes at the join. By default the kernel takes the whole chain, and the
result says which edges were added. An option stops it.

### Offset

**Input:** faces, each with a signed distance, positive outward. Faces not
listed have distance 0. The whole body is the case where all are listed.

- Sharp edges stay sharp: the neighbours are extended or trimmed until they
  meet. Growing a box gives a larger box.
- The other usual answer, rounded outside corners, is the sharp offset by `d`
  followed by a fillet of radius `d` on each convex edge. So it is F-L9 and no
  second algorithm.
- Where a face that moves is tangent to one that doesn't, there is no edge for
  them to share. It is an error (`TangentNeighbour`) that names the face to add.
- At a vertex with more than three faces, the new surfaces generally don't meet
  in one point. If they do, within tolerance, it is accepted. If not, an edge
  would have to appear: F-L2.

### Draft

**Input:** faces, a neutral plane and an angle. The pull direction is the
neutral plane's normal. Where a face crosses the neutral plane, it doesn't move.

- **Plane:** it turns about its line on the neutral plane until it makes the
  angle with the pull direction. With outward normal `n` and pull direction `p`,
  the new normal satisfies `n'·p = sin α`.
- **Cylinder along the pull direction:** a `Cone` with the same circle on the
  neutral plane. A `Cone` becomes another cone, or a cylinder.
- **Anything else** gives a ruled surface that isn't one of ours: F-L8.
- A positive angle takes material away in the pull direction.
- The angle is the result's angle and not an amount to turn by. A mould needs a
  stated minimum, and drafting twice by 3° should still give 3°.
- Tangent neighbours must be drafted together. By default they are added and
  reported, and one that can't be drafted is an error.

### Shell

**Input:** a thickness, the faces to open, and inward or outward.

1. Copy the body with new IDs (P5-6) and offset the copy: walls by the
   thickness, opened faces by 0. The copy is the **cavity** (inward), or the
   **outer skin** (outward, with the original as the cavity).
2. Its opened faces now lie exactly on the original's. Draw its opening edges on
   them, and remove the inner part.
3. Invert the cavity (S1) and join the two bodies along those edges.
4. What is left of each opened face is the rim.

**Opened faces keep distance 0.** Rejected: pushing them out past the body and
subtracting. That extends the walls beyond the opening for no reason, and they
may cross there or reach an apex.

**An opened face must meet its walls at an angle.** If its rim is rounded, the
rounding's inner copy ends a wall's thickness below the opening, so there is no
rim to make. That is `TangentNeighbour`. The caller shells first and rounds the
rim afterwards.

**Not a call to `boolean`.** The only contact between the two bodies is known
before we start. A boolean would search for it again, meet coincident faces, and
refuse any body with a sphere or torus until P5-59. So steps 2 to 4 reuse phase
5's parts, which split and sew, and skip its search (F25).

**With no opening** the result is a solid with a void (V1). Until that is in, it
is `VoidResult`.

**A rounded outside and a thicker wall.** If an outside fillet has radius `r`
and the wall is `t ≥ r`, the fillet's inner copy shrinks to nothing, and the
inside corner is sharp. This is the normal case for a moulded box, so it is in
the first version (F29).

## 4. When it doesn't fit: rules and errors

### The largest size that fits

Let `tol` be the operation's tolerance and `G = 100·tol` the guard band. Let `m`
be what is left of a face between the contact curve and the next edge: for one
fillet on a face of width `w`, `m = w − s`. For fillets on two opposite edges,
`m = w − s₁ − s₂`.

| `m` | Answer |
|---|---|
| `m > G` | It fits |
| `tol ≤ m ≤ G` | `RemnantTooSmall`. **Exactly `G` is refused,** as Q3 recommends for booleans |
| `−tol < m < tol` | `FaceConsumed`: the face is used up exactly. Lifted by F-L5 |
| `m ≤ −tol` | `SizeTooLarge`, with the largest size that fits |

The same rule serves the other operations, with `m` as:
- chamfer: the width left, `w − d`;
- shell of a box inward: the cavity's width, `w − 2t`, and for an open top its
  depth, `h − t`;
- draft of two opposite faces: the width left at the far end, `w − 2h·tan α`;
- offset: the distance left between opposite faces, and the radius left on a
  cylinder, sphere or tube that shrinks, `r − |d|`.

Where surfaces move and no strip is cut, the last two rows are one answer,
`FaceVanishes`.

The sizes themselves (`r`, `d`, `t`) must also be greater than `G`.

**Exactly at the limit, for real.** Tests use a tolerance that is a power of
two, so that `G` and `w − G` are exact, and then the next `f64` on each side of
`m = G`, `m = tol` and `m = −tol`.

### Finding what doesn't fit

Checks run before anything is changed, cheapest first:
1. widths and radii, as above;
2. the contact curve against every other edge of its face (P5-36), so that a
   fillet never runs into a hole;
3. for new surfaces: each edge keeps its direction and stays longer than `G`,
   and each loop keeps its winding (S8);
4. at the end: `validate()`, S3, S9, and faces that cross each other (P5-54).
   Only this one finds a wall that runs into a distant part of the body.

### Errors

Each names the entities by stable ID. "Stays" means that the answer is right and
won't change.

| Error | When | Lifted by |
|---|---|---|
| `InvalidOperand` | The body fails its checks, or an ID isn't in it | Stays |
| `SheetOperand` | A sheet | F-P5 (thicken); offset of sheets with it; blends on sheets F-L14 |
| `SizeTooSmall` | A size at or below `G` | Stays |
| `SizeTooLarge` | `m ≤ −tol` | Often F-L1 or F-L6. Stays where no such shape exists |
| `RemnantTooSmall` | `tol ≤ m ≤ G` | Stays: the guard band |
| `FaceConsumed` | `−tol < m < tol` | F-L5 |
| `FaceVanishes` | A face or edge shrinks away when surfaces move | Blend faces: F29. Others: F-L1 |
| `VertexWouldSplit` | More than three surfaces no longer meet in a point | F-L2 |
| `TangentNeighbour` | A moved face is tangent to one that stays, or to an opened face | Stays: the caller adds the face, or shells before rounding |
| `SmoothEdge` | A chamfer or fillet on an edge that is already smooth | Stays |
| `MixedConvexity` | An edge is convex in one part and concave in another | F-L7 |
| `UnsupportedCorner` | Unequal radii, convex with concave, or more than three edges | F-L3, F-L4 |
| `ChainEndsAtSmoothEdge` | The caller stopped a chain where the faces go on smoothly | F-L13 |
| `MeetsOtherEdge` | The contact curve crosses a hole or another edge | F-L6 |
| `NoExactBlend` | The centre or contact curves have no exact form | F-L7; spline faces F-L12 |
| `UnsupportedSurface` | No exact offset or draft | F-L10 (offset), F-L8 (draft) |
| `CannotExtend` | A surface can't be made larger, such as a cone past its apex or a spline | F-L11 for splines. Stays for the apex |
| `NoNeutralLine` | A face to draft never crosses the neutral plane at a usable angle | Stays |
| `SelfIntersection` | The final check finds faces that cross | Partly F-L1; otherwise stays |
| `CrossingUnchecked` | P5-54 can't yet compare two of the surface types | P5-56 to P5-59 |
| `VoidResult` | A shell with no opening | F28 |
| `ToleranceExceeded` | A new edge would pass the growth limit (T2) | Stays |
| `BudgetExceeded` | A step count ran out | Stays |

## 5. What it needs from other work

### From phase 5

| Task | Used for |
|---|---|
| P5-3, part of a curve | Every edge that is shortened |
| P5-4, nearest point | Measuring widths and distances |
| P5-5, split an edge | Contact curves reaching neighbouring edges |
| P5-6 and P5-6a, copy a body, new IDs, parent records | Section 6; the shell's copy |
| P5-12 to P5-14, analytic intersections and their p-curves | New sharp edges; ends of blends; the corner of two fillets |
| P5-16 to P5-18, edge against surface, point in a face | Ends of blends, vertices |
| P5-24 to P5-26, P5-29, split and assemble | Shell only (F25) |
| P5-7, sew, or what P5-1 chooses instead | Shell only |
| P5-9, measuring a body in test support | Every volume oracle |
| P5-36, curve against curve on a surface | "Does it fit" |
| **P5-54, faces and loops that cross** | **Every operation. phase-5.md has it as later work, in stage 4. This phase can't finish without it** |
| P5-56 to P5-59, cones, spheres and tori | Ends and corners on results of this phase; P5-54 on those surfaces |

**A gap that I found there: P5-16 finds where an edge meets a plane or cylinder
only.** P5-56 adds nearest points and surface pairs for the other three
surfaces, but no task intersects edges with them. This phase needs it, and so do
phase 5's own booleans (P5-59).

Chamfers of planar bodies need none of the boolean pipeline: only P5-3 to P5-6a,
13, 16, 18, 36 and 54, and S8. They could start beside phase 5, if the owner
wants that.

### From phase 4

| Task | Used for |
|---|---|
| P4-18, P4-19, the collapsed-side marker | A fillet's `Sphere` corner, whose patch has a pole at one corner; cones at an apex |
| P4-5, the crease angle | What counts as a smooth edge |
| P4-6, tangent match across a boundary | The oracle that a fillet is tangent |
| P4-10, ruled surfaces | F-L7's chamfers; F-P5's side walls |
| S0, the `kernel` crate | Where the operations live |
| P4-L12 and P4-L15, patches | F-L4's corners |

### From the tracks

| Task | Used for |
|---|---|
| B1 to B4, free halfedges and kinds | Telling solids from sheets. Shell also uses B3's `remove_faces` |
| T1 to T3, tolerances | Fitted p-curves where blends are cut at an angle |
| G1, G2, moving shapes and bodies | The pattern for F2's change of all geometry at once; tests in general position |
| G3 to G7, ellipse, closed-form p-curves, cone, sphere, torus | The new faces |
| S7, the p-curve fit | Blends cut at an angle; two fillets meeting |
| S1, S2, S3, S9 | Inverting the cavity; test bodies; curves against surfaces; each shell the right way out |
| S8, winding of every loop | Every fillet leaves a loop of lines and arcs on its end faces |
| V1 | Closed hollow bodies. P5-47 checks that the void is inside |

## 6. Stable IDs

C10: a face or edge that is kept whole keeps its ID. Pieces get new IDs and
record their parent. Applied here:

| Entity | ID | Parents recorded |
|---|---|---|
| Untouched face, edge or vertex | Kept | |
| Face beside a chamfer or fillet, which loses a strip | New: what is left is a piece | The old face |
| Edge shortened by a blend | New, for the same reason | The old edge |
| The blended edge, and a vertex it ended at | Retired | |
| New chamfer or fillet face | New | The edge it replaces. One face for each edge of a chain |
| Corner face | New | The vertex it replaces |
| Contact edge | New | The face it lies on and the blended edge |
| Face, edge or vertex with moved geometry, by offset or draft | **Kept** (F-QA) | |
| Shell, inward: outside faces and edges | Kept | |
| Shell, inward: inside faces, edges and vertices | New | The outside entity that each came from |
| Shell, outward | The original's faces keep their IDs and are now inside; the outer skin is new | As above |
| Rim, left from an opened face | New: it is a piece | The opened face |
| Face or edge that disappears | Retired | |

- **Parents are direct only,** so after two fillets a face's parent may be an ID
  that is no longer in the body (P5-QB).
- **One fillet changes the IDs of both neighbours.** That is what C10 says, and
  the parent record is there so that phase 6 can follow it. The alternative is
  F-QB.
- **Moved and not split.** An offset face is still the face that the caller
  pointed at. C10 doesn't cover this, because a boolean never moves a surface.
- Every operation also returns the full account by stable ID, in P6-1's form
  (phase-6.md, section 7), as P5-29 does. A trimmed face is a piece of itself.

## 7. Oracles

None of these use `kernel`, `intersect` or the offset and blend code. Volumes
and areas are measured by P5-9 in test support, which integrates over faces.
Every formula below was derived here and checked by numerical integration or on
a grid, in a throwaway script.

Boxes are `a × b × c`; cylinders have radius `R` and height `h`.

| Case | Exact volume |
|---|---|
| One edge of length `L`, chamfered `d₁`, `d₂`, angle `θ` | Less `½·d₁·d₂·L·sin θ` |
| Box, all 12 edges chamfered `d` | `abc − 2d²(a + b + c) + 6d³` |
| Cylinder, one rim chamfered `d` | Less `πd²(R − d/3)` |
| One edge of length `L`, filleted `r`, square ends, angle `θ` | Convex: less `r²(cot(θ/2) − (π − θ)/2)·L`. Square edge: `(1 − π/4)r²L`. Concave: the same with the angle outside the material, added |
| Two fillets meeting at a square corner | Less both edges at full length, plus the overlap `r³(5/3 − π/2)` |
| Box, all 12 edges filleted `r` | With `a' = a − 2r` and so on: `a'b'c' + 2r(a'b' + b'c' + c'a') + πr²(a' + b' + c') + (4/3)πr³` |
| Cylinder, one rim filleted `r` | Less `2πr²[(1 − π/4)(R − r) + r/6]` |
| Hole of radius `R`, rim filleted `r`; boss of radius `R` on a plate | Less, or plus, `2πr²[(1 − π/4)(R + r) − r/6]` |
| Box grown by `d`, sharp corners | `(a + 2d)(b + 2d)(c + 2d)` |
| Box, four sides drafted `α` from the base | `abc − (a + b)c²·tan α + (4/3)c³·tan²α` |
| The same, neutral plane at half height | `abc + c³·tan²α / 3` |
| Cylinder drafted `α` from the base | `πh(R² + Rρ + ρ²)/3`, with `ρ = R − h·tan α` |
| Box shelled inward `t`, top open | `abc − (a − 2t)(b − 2t)(c − t)` |
| Box shelled outward `t`, top open | `(a + 2t)(b + 2t)(c + t) − abc` |
| Cylinder shelled inward `t`, top open | `πR²h − π(R − t)²(h − t)` |
| Filleted box, closed, shelled inward `t < r` | The rounded box less the one with the same `a'b'c'` and radius `r − t` |

Others:
- **Counts by hand.** All 12 edges of a box: filleted `V = 24, E = 48, F = 26`;
  chamfered `V = 32, E = 48, F = 18`. A cylinder with one rim done: `V = 3, E =
  5, F = 4`. A box with an open top shelled: `F = 11`, genus 0.
- **Distance to the original.** Every sampled point of an offset face is `|d|`
  from the old surface, by that surface's own equation.
- **The ball.** Every sampled point of a fillet is `r` from a centre that the
  test works out by hand, and every centre is `r` from both neighbours.
- **Tangency** along contact edges, by P4-6's measure.
- **Draft angle:** the normal against the pull direction, at samples.
- **Undoing.** Offset by `d` then `−d` gives the first body's geometry. Draft by
  `α` then 0 the same.
- **Order.** Filleting edges one at a time and all at once give the same body,
  when they don't meet.
- **Motion.** Moving the body first or last gives the same result.

## 8. Tasks and waves

Each is one change with a 20-30 minute review, tests first. Each **decision**
goes into decisions.md with the rejected alternative. Dependencies name the last
task needed, not everything in section 5.

### Stage 0: shared

- [ ] **F1. The contract.** _Decision._ The options, the result with its account
  of changes, and `FeatureError` with section 4's variants, non-exhaustive.
  Operands are taken and handed back as P5-2 decides (Q7). Decision: several
  edges or faces in one call is one change, all or nothing. Rejected: doing what
  it can and reporting the rest, as OpenCascade can, which returns a body with a
  hole.
  **Oracle:** each variant's message; a failed call leaves the operand's record
  bit for bit. _Depends on: P5-2, P5-6a, P4-21._
- [ ] **F2. New geometry for existing topology.** _Decision._ An operation in
  `topology` that replaces any set of surfaces, curves, p-curves and vertex
  positions at once. Structure and IDs don't change, and the body is unchanged
  on failure. Today only `make_*` sets geometry. Decision: all at once.
  Rejected: a setter for each entity, which passes through states where nothing
  fits. If G2 has built this for moves, extend it.
  **Oracle:** replace with equal geometry, and the record is equal; replace a
  box's geometry with a larger box's. Tests: a missing p-curve and a stale
  handle refused. _Depends on: G2, T1._
- [ ] **F3. What kind of edge is it?** _Decision._ Convex, concave, smooth or
  seam, and the angle through the material, at samples along the edge. Public,
  so a caller can select by it. Mixed along one edge is `MixedConvexity`.
  Decision: smooth is an angle between normals strictly less than P4-5's crease
  angle (`<`), the same rule for both. Rejected: a separate limit for blends. An
  imported body may need a larger one, so it is an option.
  **Oracle:** wedges of known angle; both sides of a notch. Boundaries: normals
  just under, at and just over the angle; 180° (a knife edge). _Depends on:
  P4-5, S2._
- [ ] **F4. Chains of smooth edges.** _Decision._ From an edge, follow edges
  that meet tangentially between the same two smooth runs of faces. Open and
  closed chains. Decision: follow by default and report. Rejected: blending only
  what was named, which stops a fillet in the middle of a smooth side.
  **Oracle:** the rim of a slot; a box edge, whose chain is itself. Boundary:
  tangents just under, at and just over the crease angle. _Depends on: F3._
- [ ] **F5. Exact offset surfaces.** _Decision._ Section 2's table, as a
  function from a surface and a distance to a surface of the same type with the
  same `(u, v)`. Decision: the frame is moved so that `(u, v)` is kept.
  Rejected: keeping the frame, which would shift every p-curve on a cone.
  Rejected too: a surface type that holds another surface and a distance; it
  would bring its own singular points and records into every later
  algorithm.
  **Oracle:** `S'(u,v) = S(u,v) + d·n(u,v)` with the test's own arithmetic; then
  each implicit equation. Boundaries: a radius left at just under, at and just
  over the extent limit (accepted or refused as each constructor does); a cone's
  domain that reaches its apex. _Depends on: G5, G6, G7._
- [ ] **F6. Larger domains.** The same surface with a domain that covers given
  points, and no change in parameters: all five analytic types. Angles beyond a
  full turn, and a cone past its apex, are `CannotExtend`.
  **Oracle:** equal points at equal parameters, bit for bit. Boundaries: exactly
  a full turn (`<=` allowed); a cone exactly to its apex. _Depends on: G7._
- [ ] **F7. Does the strip fit?** _Decision._ For contact curves on a face: the
  width left, and whether they meet any other edge, by section 4's table. It
  returns the largest size that fits where there is a closed form. Decision:
  compare in model space. Rejected: in `(u, v)`, where angles and lengths mix.
  **Oracle:** rectangles and discs by hand, with and without a hole. Boundaries:
  `m` at `G` (refused), and one step either side; the same at `tol` and `−tol`;
  a hole that touches the curve. _Depends on: P5-36._

### Stage 1: chamfers

- [ ] **F8. Chamfer geometry.** _Decision._ Contact curves and the new surface,
  for two planes and for surfaces on one axis. Three ways to give the size.
  Decision: distance is along the face. Rejected: the straight distance from the
  edge, which on a cylinder depends on the radius.
  **Oracle:** plane and cone equations by hand. Boundaries: an angle just above
  0 and below the face angle; a cone within the angular tolerance of a plane or
  cylinder becomes that type, matching G5. _Depends on: F5, F3._
- [ ] **F9. Replace an edge by a face.** _Decision._ Section 2's operator
  sequence, for an edge with three-edge vertices at both ends. The geometry is
  given to it. New IDs by section 6. Decision: Euler operators on the spot.
  Rejected: the boolean wedge; and rebuilding the whole body.
  **Oracle:** `V+2, E+3, F+1` and `validate_structure()` on every edge of a box,
  a wedge and a plate with a hole; the account of changes by hand. Seeded random
  order over a box's edges. _Depends on: F2, P5-5, P5-6a, B2._
- [ ] **F10. Chamfer a straight edge.** The first whole operation. Planar
  neighbours, ends on any plane, convex and concave.
  **Oracle:** section 7's volumes for `θ` of 60°, 90° and 120°, and for a
  slanted end. Boundaries: `d` so that `m` is just under, at and just over `G`;
  and at `w`. Tests: a chamfer that would reach a hole. _Depends on:
  F7, F8, F9, P5-54._
- [ ] **F11. Chamfers that meet at a corner.** _Decision._ Two or three of the
  edges at a corner of three planes. Unequal distances are allowed, since planes
  always meet. Decision: the new planes run on until they meet. Rejected as the
  default: cutting the corner off.
  **Oracle:** the 12-edge box, its volume and `V = 32, E = 48, F = 18`; a
  tetrahedron. Boundaries: all 12 edges of a box at `d = w/2`, where faces
  shrink to points, and `m` at `G` either side. _Depends on: F10._
- [ ] **F12. Chamfer a rim.** Closed circular edges, where a seam ends on the
  edge. The operator sequence is its own: one vertex, one seam on one side, none
  on the other.
  **Oracle:** `V = 3, E = 5, F = 4`; the volume; a hole's rim; a boss.
  Boundaries: `d` against `R` on the cap and against `h` on the side. _Depends on: F10._

### Stage 2: fillets

- [ ] **F13. The rolling ball, exact cases.** _Decision._ From two surfaces, a
  radius and a side, the centre curve, the contact curves and the new `Cylinder`
  or `Torus`, as section 3's table. Decision: the centre curve's type decides.
  Rejected: a list of pairs of neighbours, which is longer and says the same.
  **Oracle:** the ball test of section 7. Boundaries: an angle `θ` near 0 and
  near 180°, where the setback grows or vanishes; axes just under and at the
  angular tolerance from parallel. _Depends on: F5, P5-14._
- [ ] **F14. Fillet a straight edge.** Two planes, or a plane and a cylinder
  along its axis. Ends on planes: a `Circle` when square, an `Ellipse` when not,
  with a fitted p-curve on the fillet.
  **Oracle:** section 7's volumes, convex and concave; tangency by P4-6.
  Boundaries: `r` just under, at and just over the largest that fits: `w − r >
  G` fits, `w − r = G` is refused; then `r = w` (`FaceConsumed`) and beyond
  (`SizeTooLarge`); two opposite edges with `r₁ + r₂`. _Depends on:
  F9, F13, F7, P5-54, S7, S8._
- [ ] **F15. Corners of three equal fillets.** _Decision._ The `Sphere` patch,
  for three planes at any angles, all convex or all concave. Decision: the
  sphere's pole goes at one corner of the patch, with a marker there. Two sides
  are then exact meridians, and for a square corner the third is the equator,
  also exact. Rejected: a pole outside the patch, which needs no marker but
  three fitted p-curves.
  **Oracle:** the 12-edge box, its volume, area and `V = 24, E = 48, F = 26`; a
  tetrahedron. Boundaries: radii that differ by less than `tol` count as equal
  (`<`), at it `UnsupportedCorner`. _Depends
  on: F14, P4-19._
- [ ] **F16. Corners of two equal fillets.** The two cylinders meet along part
  of an ellipse, and the third edge stays sharp.
  **Oracle:** the volume with `r³(5/3 − π/2)`; the ellipse lies in the plane
  that halves the corner. Boundary: the third edge just longer than `r` by `G`,
  and either side. _Depends on: F14, P5-14._
- [ ] **F17. Fillet a rim.** A `Torus`, with both its seams' positions stated.
  Convex and concave: shaft end, hole, boss. Other faces are compared with the
  new one by their range of radius and height about its axis. If the ranges
  overlap and P5-54 can't decide, it is `CrossingUnchecked`.
  **Oracle:** section 7's volumes; counts. Boundaries: `r` against `h`; `r` just
  under, at and just over the torus limit: until F19, `R − 2r ≤ tol` is refused,
  as G7 has it. _Depends on: F12, F13._
- [ ] **F18. Fillets along a chain.** Lines and arcs that meet smoothly, open
  and closed: cylinders and tori that share the arc where they join.
  **Oracle:** a slot's rim: straight parts as an edge, ends as half a hole's
  rim; tangency at each join. _Depends on: F4, F14, F17._
- [ ] **F19. Rounds larger than half the shaft.** _Decision._ A `Torus` whose
  tube is as large as its ring, or larger, when `v` stays on the outer part and
  off the axis by more than the tolerance. It changes G7's rule. Decision: limit the domain. Rejected: a spline, which loses
  an exact surface; and refusing, which refuses ordinary pins.
  **Oracle:** the implicit equation; the rim volume for `R/2 < r < R`.
  Boundaries: ring and tube equal, and one step either side; a domain that just
  reaches the axis. `r = R` is `FaceConsumed`: the cap is gone and the torus is
  a sphere (F-L5). _Depends on: F17. Better as part of G7 from the start: F-QC._

### Stage 3: offset and draft

- [ ] **F20. Edges and vertices from new surfaces.** _Decision._ Given a new
  surface for some faces: each sharp edge's new curve, on the right branch; each
  vertex where its surfaces meet; new p-curves; larger domains where needed.
  Planes and cylinders. Decision: one branch is chosen as the nearest to the old
  edge. Rejected: following the branch while the surface moves in small steps.
  **Oracle:** box corners by solving three plane equations in the test; a plane
  and cylinder. Tests: four planes that still meet in a point accepted, and
  `VertexWouldSplit` when they miss: at the tolerance, under and over. _Depends
  on: F2, F6, P5-14, P5-16._
- [ ] **F21. Did the topology survive?** _Decision._ Each edge runs the same way
  and is longer than `G`; each loop keeps its winding; then P5-54. Otherwise
  `FaceVanishes`, with the faces. Decision: compare each edge's direction, not
  only the winding. Rejected: winding alone. A face shrunk past nothing in both
  directions is turned by half a turn and still winds the right way.
  **Oracle:** a block with a step, where the step closes up at a known distance.
  Boundaries: `m` at `G`, `tol` and `−tol`, each with one step either side.
  _Depends on: F20, P5-54, S8._
- [ ] **F22. Offset faces.** One, some or all; outward and inward; sharp edges
  only.
  **Oracle:** grown and shrunk boxes; a hole made larger; one face of a block;
  distance to the original; there and back again. Boundaries: shrinking a box of
  width `w` by just under and at `(w − G)/2`; a hole's radius to `G`. Round
  trip. _Depends on: F5, F21, F1._
- [ ] **F23. Smooth edges and seams that move.** Section 2's second and third
  rules, so that filleted bodies can be offset. Cones, spheres and tori join
  here. A moved face tangent to one that stays is `TangentNeighbour`.
  **Oracle:** a filleted box grown by `d` is the same box with radius `r + d`
  outside, by volume and counts; p-curves of smooth edges are unchanged, bit for
  bit. Boundary: inward by `r − G`, and either side. _Depends on:
  F22, F15._
- [ ] **F24. Draft.** _Decision._ Planes, then cylinders and cones along the
  pull direction, as two PRs. Decision: the angle is the result's. Rejected:
  turning by the angle, which makes the result depend on where the face started.
  **Oracle:** section 7's three volumes; the normal's angle; a drafted hole;
  draft to 0 gives the first body. Boundaries: `w − 2h·tan α` at `G`, and either
  side; an angle just under and at the angular tolerance; a face parallel to the
  neutral plane (`NoNeutralLine`); a negative angle. _Depends on:
  F21, F1. The second PR: F23 for tangent neighbours._

### Stage 4: shell

- [ ] **F25. Join along known curves.** _Decision._ Take two bodies, and curves
  that both contain. Split the faces of one along them, drop the parts named,
  and join the rest, with phase 5's split and assembly. The curves must lie in
  the faces and be given with their p-curves; nothing is searched for. Decision:
  reuse those steps and skip the search. Rejected: calling `boolean` (section
  3).
  **Oracle:** a box in a box with one shared face, counts and volume by hand;
  two shared faces that meet. Tests: a curve that isn't in its face is refused,
  at the tolerance and either side. _Depends on: B3, P5-7 (or P5-1's choice),
  P5-26, P5-29, S1._
- [ ] **F26. Shell with openings, inward.** The cavity by F22 and F23, then F25.
  One opening; several apart; several that meet.
  **Oracle:** box and cylinder volumes; `F = 11`; a tube from two openings,
  genus 1; a box with its upright edges rounded and `t < r`; an opened face with a
  rounded rim is `TangentNeighbour`. Boundaries: `w − 2t` at `G`, and either
  side; `h − t` the same; `t` itself at `G` (refused) and over.
  _Depends on: F25, F23._
- [ ] **F27. Shell outward, and a thickness for each face.** Outward swaps the
  roles. Per-face thickness passes straight to the offset. Faces that are
  tangent must have equal thickness: otherwise `TangentNeighbour`.
  **Oracle:** the outward volume; a box with five different walls by arithmetic.
  _Depends on: F26._
- [ ] **F28. Closed hollow bodies.** No opening: the inverted cavity becomes a
  void of the same solid. Lifts `VoidResult`.
  **Oracle:** the difference of two volumes; V1's links, S9's signs and P5-47's
  containment. _Depends on: F26, P5-47._
- [ ] **F29. Fillets that vanish inside.** _Decision._ When an offset takes away
  all of a blend's radius, remove the blend face first: its neighbours extend
  until they meet in a sharp edge, and corner spheres become vertices. Then
  offset. Decision: recognise a blend by its geometry: a cylinder, torus or
  sphere tangent to its neighbours all along. Rejected: relying on parent
  records, which imported bodies lack.
  **Oracle:** a filleted box shelled with `t > r` has the box cavity, by volume
  and counts; F14 undone gives the first body. Boundaries: what is left of the
  radius is `m = r − t`, by section 4: `m > G` keeps the blend; `tol ≤ m ≤ G` is
  `RemnantTooSmall`, since a sharp corner would be off by far more than the
  tolerance; `m < tol` removes it. Each limit with one step either side. May be
  two PRs: edges, then corners. _Depends on: F26, F21._

### Stage 5: closing the first version

- [ ] **F30. Hard cases, and one operation after another.** A corpus recorded
  before the stage it tests, as task 14b was; it starts with F10 and grows.
  Near-flat edges, near-equal radii, thin walls, bodies at 1 km, rotated copies.
  Then chains: draft, fillet, shell; the same with the order changed; a boolean
  on each result. An audit of comparisons, as P5-72 does.
  **Oracle:** section 7's, or a closed form beside the case. _Depends on: F19,
  F24, F29, P5-59._

### Waves, first version

Tasks in one row can run in parallel once their dependencies are merged. The
limit of three open PRs still applies.

| Wave | Blend lane | Surface lane | Needs first |
|---|---|---|---|
| 1 | F3, then 4 | F5, F6, F2 | F1; G7; G2; P4-5 |
| 2 | F7, F8, F9 | F20 | P5-36; P5-14 |
| 3 | F10, then 11 and 12 | F21, then 22 | P5-54 |
| 4 | F13, 14, then 15, 16, 17 | F24; F25 | S7; S8; P5-29; breaker pass on chamfers |
| 5 | F18, F19 | F23, then 26 | F15 for 23 |
| 6 | | F27, 28, 29 | |
| 7 | F30 | | P5-59 |

### Later tasks

Less certain, and sized only roughly.

- **F-L1. Faces that vanish, in general.** As the distance grows from 0 to `d`,
  find the first edge or face that shrinks to nothing, repair the topology
  there, and go on. Planes first, then curved faces. Rejected: intersecting
  every surface with every other (section 2). **Oracle:** stepped blocks, whose
  volume by distance is a known piecewise polynomial. _Depends on: F21._
- **F-L2. Vertices that split.** Four or more faces that no longer meet: a new
  edge, and which pair it joins. **Oracle:** a pyramid with a rectangular base,
  offset by unequal distances. _Depends on: F-L1._
- **F-L3. Corners with unequal radii, and convex with concave.** Three planes.
  Where a larger ball rolls on past a smaller fillet, the face is exact (a torus
  or cylinder). **Oracle:** the ball test; volumes by one integral. _Depends on:
  F15, F18._
- **F-L4. Corners with a patch.** More than three edges, or a chosen distance
  back from the corner. Fillets end on a patch with tangent sides. Also the
  cut-off chamfer corner. **Oracle:** P4-6 round the patch; a symmetric corner's
  patch is symmetric. _Depends on: P4-L12, P4-L15, F-L3._
- **F-L5. A face used up exactly.** A full round: two fillets that meet,
  tangent, where a face was; a rim with `r = R` that becomes a sphere. Lifts
  `FaceConsumed`. **Oracle:** a plate's edge with `2r = w`, a half cylinder; the
  domed pin. Boundary: `m` at `±tol`, and either side. _Depends on: F14, F19,
  F29._
- **F-L6. Blends that run over other edges.** The contact curve leaves its face,
  at a hole or a step. The ball goes on along the edge, or onto the next face.
  Two or three PRs. **Oracle:** the ball test on each part. _Depends on: F-L7._
- **F-L7. Blends with no exact surface.** Fillets along an oblique cut, or where
  two cylinders cross. The centre curve comes from the intersection of two
  offset surfaces; the sections are exact arcs, and the spline through them is
  fitted to the caller's tolerance. Chamfers become ruled. Also edges that
  change from convex to concave: stop where the faces are tangent. Three PRs.
  **Oracle:** exact cases forced down this path equal F14 and F17 as point sets;
  the ball test within tolerance; the symmetric T of two equal pipes. Boundary:
  error just under, at (`<=` passes, as a fit does) and over. _Depends on:
  P5-15, P4-13, P4-17, task 33._
- **F-L8. Draft of other faces, and from a parting line.** A general face
  becomes ruled along its neutral curve. A split line drafts both ways from it.
  A pull direction apart from the neutral plane's normal. **Oracle:** the angle
  at samples; a split-drafted box by volume. _Depends on: F24, P4-10, P5-50._
- **F-L9. Rounded offsets.** F22 then fillets of radius `d`. **Oracle:** a box
  grown by `d`: `abc + 2d(ab + bc + ca) + πd²(a + b + c) + (4/3)πd³`. _Depends
  on: F22, F15._
- **F-L10. Offsets of spline surfaces.** Fitted to the caller's tolerance, with
  the same `(u, v)`. Refused where the distance reaches the radius of curvature
  on that side. **Oracle:** spline spheres and cylinders against exact
  ones; the distance at samples. Boundary: `|d|·κ` just under 1, at 1 (refused)
  and over. _Depends on: 27, 33, F5._
- **F-L11. Extending spline surfaces.** Straight on, or with curvature. How far
  is safe is the question. **Oracle:** a surface cut from a larger one,
  extended, compared with it. _Depends on: 28, P4-15._
- **F-L12. All five on bodies with spline faces.** One PR for each operation.
  **Oracle:** the analytic twin. _Depends on: F-L7, F-L10, F-L11, P5-68._
- **F-L13. Variable radius, and blends along part of an edge.** Radius given at
  points along the edge. Between two planes with a radius that grows evenly
  along a straight edge, the exact face is a `Cone`, with its apex on the line
  of the edge (derived and checked here). Otherwise fitted, as F-L7. **Oracle:**
  equal radii give F14; the cone's equation; tangency. Boundary: a radius that
  falls to `G`. _Depends on: F-L7._
- **F-L14. More blends.** Curvature-continuous (G2) and conic sections; a fillet
  between two faces that share no edge; blends on sheets. **Oracle:** task 29's
  curvature measure, and P4-6. _Depends on: F-L7, B4._
- **F-L15. Speed.** Times against edge and face count. No target until there are
  numbers. _Depends on: F30._

## 9. Proposals beyond the five

The owner asked for thoughts on other features. These are the lead's proposals,
with my view of each. **None is agreed.** Those that tracks.md holds already are
named by its labels.

| | Proposal | My view |
|---|---|---|
| M1, M2 | Mass properties, as earlier shared work | **Agree.** tracks.md has the tasks. S9 needs M1 anyway |
| N1 to N3 | Basic queries, as earlier shared work | **Agree in part.** They are the public form of phase 5's parts, so they can't come much earlier. N2 helps a caller choose an edge or face |
| TR-3 | Mirror | **Agree, but it isn't "mostly transforms".** See below. tracks.md recommends a task and has none yet |
| F-P1 | Linear and circular patterns | Agree |
| F-P2, P3 | Simple, counterbored and countersunk holes | Agree. Countersinks wait for cones in booleans (P5-59) |
| F-P4 | Split a body by a plane or surface | **No new algorithm:** P5-50 splits by a sheet. Only a plane as the tool is left |
| F-P5 | Thicken a sheet | Agree. It follows shelling |
| | Basic tessellation earlier than phase 7 | **Agree.** tracks.md's TR-7, not a task here |
| | Ribs | Later, after P4-L14 ("up to a face"). Worth doing, small by then |
| | Modelled threads | No operation. A helical sweep (P4-30) and a boolean with spline faces (P5-68) make one. A screw thread is usually better as a note on the model |
| | Wrap and emboss | Not now. Wrapping is a map from one surface to another, and deserves its own design |
| | Removing or moving faces on imported bodies | Stays a non-goal as a goal in itself. **But F22 does move faces of an imported body:** F-QD |

- [ ] **F-P1. Patterns.** Copies along a line, round an axis, or at given
  places, then one union or subtraction (P5-52). Each copy has new IDs with the
  original as parent, and the result says which copy each face came from.
  **Oracle:** a plate with `n` holes: volume and genus `n`; a full circle of `n`
  has no doubled copy. Boundaries: copies that just touch; `n` of 1.
  _Depends on: G2, P5-52._
- [ ] **F-P2. Simple holes.** A place, a direction and a diameter; blind with a
  flat or pointed end, through everything, or up to the next face. A cylinder
  made long enough, and a boolean. The result names the wall and the bottom.
  **Oracle:** `πr²h`; genus; a hole through two walls. Boundaries: a depth that
  leaves a floor of `G`, and either side; a hole that breaks out of a side.
  _Depends on: P5-42; a pointed end: P5-59; up to a face: P4-L14._
- [ ] **F-P3. Counterbores and countersinks.** A tool made by revolving one
  profile (P4-24, P4-27).
  **Oracle:** sums of cylinders and frusta. Boundary: a head diameter equal to
  the hole's is refused, greater by more than `G` accepted. _Depends
  on: F-P2, P5-59._
- [ ] **F-P4. Split by a plane.** A sheet large enough to cross the body, then
  P5-50. Both pieces, or the one on a chosen side.
  **Oracle:** volumes add up; a section's area in closed form. Boundary: a plane
  at the tolerance from a face. _Depends on: P5-50._
- [ ] **F-P5. Thicken a sheet.** One side, the other, or both. The sheet, its
  offset copy, and side walls along each boundary edge: a plane or cylinder
  where exact, else ruled (P4-10).
  **Oracle:** a flat sheet: area times thickness; a piece of cylinder, in closed
  form. Boundary: inward on a cylinder to a radius of `G`, and either side.
  _Depends on: F23, P5-7, B4._

**What a mirror needs,** for whoever writes the task that TR-3 recommends. I
don't define it here, since moving shapes belongs to the G track.
- `Frame` is right-handed, and G1 leaves mirrors out for that reason. The mirror
  of a cylinder is a cylinder with its axis turned round, so `v` becomes `−v`,
  and every p-curve on it is reflected. A plane's p-curves can stay, with its
  normal reversed.
- Loops reverse as well, as in S1. A mirrored copy has new IDs, with the
  originals as parents.
- **Oracle:** the plain reflection of sampled points; volume unchanged; mirrored
  twice is the original in shape.

**My order:** M1 now; N1 and N2 when phase 5 has their parts; mirror after G2.
Then simple holes, patterns and splitting by a plane as soon as their booleans
exist, since each is small and used often. Thickening and headed holes last.

## 10. How this compares with other kernels

Read on 2026-12-12; documentation only, and nothing was run. "Not listed" means
that the linked page has no such entry, which isn't proof of absence.

Sources for **OpenCascade** ("OCC"):
[modelling guide](https://occt3d.com/dev/doc/overview/html/occt_user_guides__modeling_algos.html),
[MakeFillet](https://occt3d.com/dev/doc/refman/html/class_b_rep_fillet_a_p_i___make_fillet.html),
[MakeChamfer](https://occt3d.com/dev/doc/refman/html/class_b_rep_fillet_a_p_i___make_chamfer.html),
[MakeOffsetShape](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset_a_p_i___make_offset_shape.html),
[MakeThickSolid](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset_a_p_i___make_thick_solid.html),
[DraftAngle](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset_a_p_i___draft_angle.html),
[MakeCylindricalHole](https://occt3d.com/dev/doc/refman/html/class_b_rep_feat___make_cylindrical_hole.html),
[BRepGProp](https://occt3d.com/dev/doc/refman/html/class_b_rep_g_prop.html),
[DistShapeShape](https://occt3d.com/dev/doc/refman/html/class_b_rep_extrema___dist_shape_shape.html),
[SolidClassifier](https://occt3d.com/dev/doc/refman/html/class_b_rep_class3d___solid_classifier.html).

**Others:**
- **truck:** [shape
  operations](https://docs.rs/truck-shapeops/latest/truck_shapeops/all.html)
  lists only `and`, `or` and helpers, and the
  [builder](https://docs.rs/truck-modeling/latest/truck_modeling/builder/index.html)
  has none of the five. Its published docs may be older than its repository.
- **CGAL:** its [package list](https://doc.cgal.org/latest/Manual/packages.html)
  has Minkowski sums of polyhedra, and nothing for B-rep blends was found in the
  part read.
- **fornjot:** [shut down](https://github.com/hannobraun/fornjot).
- **CadQuery:** its
  [API](https://cadquery.readthedocs.io/en/latest/apireference.html), on top of
  OCC, is a fair list of what users expect.

| Capability | OCC | First version | Target | Closed by |
|---|---|---|---|---|
| Chamfer: one distance, two, distance and angle | Yes, all | Yes, on edges with an exact result | Any edge | F8 to 12; F-L7, L12 |
| Fillet, constant radius | Yes | Yes, on edges with an exact result | Any edge | F13 to 19; F-L7, L12 |
| Fillet, variable radius | Yes: linear, by law or by points | No | Yes, exact where it can be | F-L13 |
| Fillet sections | Rational (default), quasi-angular, polynomial | Exact cylinder, torus, sphere | Exact arcs; G2 and conic as well | F13; F-L14 |
| Follow smooth edges | Yes, always | Yes, with an option to stop | The same | F4, 18 |
| Corners of three edges | Yes, with different radii and convexity | Equal radii, one convexity; any chamfers | The same as OCC | F11, 15, 16; F-L3 |
| Corners of four edges or more | A chain that ends there is "not handled" | No | Yes | F-L4 |
| Blend that runs past its end face or over an edge | "Not handled" when not contained in the bounding face | `MeetsOtherEdge` | Yes | F-L6 |
| When one part fails | Can return a partial shape with a hole, and says which parts failed | Error, operand unchanged, largest size that fits | The same | F1, 7 |
| Offset a body or faces | Yes; needs C1 neighbours; may fail where more than three edges meet | Analytic surfaces | Splines as well | F22, 23; F-L2, L10 |
| Outside corners of an offset | Rounded (default) or sharp | Sharp | Both | F22; F-L9 |
| Offset that crosses itself | The caller must keep it small; removal "not implemented" | **Detected, never returned** | Faces that vanish are handled | F21, 29; F-L1 |
| Shell | Yes, faces to open, offset of either sign | Yes, inward and outward, each face its own thickness | Splines | F26, 27; F-L12 |
| Closed hollow body | (source to confirm) | Yes | The same | F28 |
| Shell thicker than the outside fillet | Not documented | **Yes, sharp inside corners** | The same | F29 |
| Draft | Planes, cylinders, cones; tangent faces are taken along; not if the topology would change | The same, cylinders along the pull direction only | Any face, parting lines | F24; F-L1, L8 |
| History | Yes: generated, modified, deleted | Yes, by stable ID, with parents kept in the body | The same | F1, section 6 |
| _Proposals:_ holes | Cylindrical: through, blind, to the next face, between limits. CadQuery adds counterbore and countersink | No | Yes | F-P2, P3 |
| Mirror, patterns | Transforms. CadQuery has both | No | Yes | TR-3, F-P1 |
| Split | By a tool, in the boolean module | P5-50 | Yes | F-P4 |
| Thicken | Yes, the "simple" mode | No | Yes | F-P5 |
| Mass properties | Yes, with an estimate of the error on request | No | Yes, always with an error | M1, M2 |
| Distance, point in solid | Yes | No | Yes | N1 to N3 |
| Ribs and grooves | Yes (guide) | No | Yes | After P4-L14 |
| Removing features | Yes (guide) | No | Non-goal today | F-QD |
| Closed-source kernels | Parasolid and ACIS: every row, with many more corner types (source to confirm) | | | |

**Where the first version is behind:** edges where a hole leaves a curved wall,
or a pipe meets a pipe (F-L7). That is the largest gap, and comes first among
the later tasks (F-QF).

**Where we aim to be better:** a result that crosses itself is never returned;
exact surfaces stay exact; a refusal says what size would fit.

## 11. What to recheck, and risks

**When phase 5 is done**
- **Every size.** Least certain: F9, 12, 15, 20, 23, 25 and 29.
- **P5-1's choice.** If results are built from counts and not sewn, F25 changes
  completely. F9 doesn't.
- **P5-54:** which surfaces it covers, and what it says about faces that only
  touch at a shared edge. Tangent neighbours must pass.
- **P5-5 and P5-6:** whether IDs can be assigned as section 6 needs.
- **G7 and Q11:** if the torus can be larger than its ring from the start, F19
  shrinks.
- **G2:** whether it already replaces all geometry at once (F2).
- **Q3's answer** sets `G` and its `<=`. Section 4 copies it.
- **Poles:** whether P4-19's marker works on a patch where only one corner is a
  pole (F15). Phase 4's examples are whole sides of cones and spheres.
- **The tracks' labels**, and any gap in section 5 that another task has filled.

**To open before citing.** None was opened. All are (source to confirm): work on
rolling-ball and canal surfaces; offset surfaces and their self-crossings;
"variable-radius" envelopes; the straight skeleton for F-L1. Patrikalakis and
Maekawa's book, which phase 5 also wants, is said to cover offsets.

**Risks**
1. **Real edges are often not exact.** Imported parts have fillets as splines
   and planes that are a hair off square. The first version then answers
   `NoExactBlend`. How often is not yet known.
2. **The angular tolerance is very tight:** 1e-11 rad. An import whose faces are
   tangent only to 1e-5 has sharp edges everywhere. Intersecting nearly tangent
   surfaces is badly conditioned, so F20 must refuse when the angle makes the
   new edge uncertain by more than its tolerance, and not guess.
3. **A final check is only as good as P5-54.** Where it can't decide, the answer
   is an error.
4. **Corner cases multiply.** Each new kind of corner is its own design. The
   table of refusals is long on purpose.
5. **Order of operations matters to users.** Fillet then shell, and shell then
   fillet, are different bodies. F30's chains record what each gives.

## 12. Questions for the owner

**About the five**

- **F-QA. Does a moved face keep its ID?** C10 speaks of entities kept whole or
  split. Offset and draft do neither: the face stays, but its surface changes.
  **Recommended: it keeps its ID,** and the result lists it as moved. One old
  face is one new face, so there is no choice of piece to make. Alternative: a
  new ID with a parent, as for a trimmed face, which breaks every reference to a
  body's sides when it is drafted.
- **F-QB. A trimmed face gets a new ID, even when one piece is left.** C10 read
  plainly. **Recommended: yes,** the same rule as booleans. The cost is that one
  fillet renames both neighbours, and a name must be followed through parents.
  Alternative: keep the ID when exactly one piece is left. But that depends on
  the numbers: a wider cut that leaves two pieces would change the names, which
  is what C10 set out to avoid.
- **F-QC. A torus whose tube is as large as its ring.** Q11 recommends refusing
  it. Then no shaft can have its end rounded by half its radius or more.
  **Recommended:** allow it in G7 from the start, for the outer part only. If not, F19 does it here.
- **F-QD. Moving faces of an imported body.** design.md lists
  "Direct/synchronous modeling (push-pull on imported bodies)" as a non-goal.
  Offsetting one face of an imported body is exactly a push-pull. The operation
  can't tell an imported body from one that we built, and shouldn't.
  **Recommended:** reword the non-goal, so that what stays out is recognising
  features and keeping relations such as "these holes stay equal" (section 14).
  Alternative: make offset of single faces private, and offer only whole-body
  offset and shell.
- **F-QE. Where does blend and offset surface code live?** It needs both
  intersection and construction, and design-changes.md 2.14 says `construct` and
  `intersect` don't know each other. **Recommended:** a crate `blend`, over both
  and under `kernel`, for the same reason that those two exist: surfaces can be
  tested without bodies. Alternative: a module in `kernel`.
- **F-QF. Is the first version's line in the right place?** It leaves out
  fillets where a curved wall meets a slanted plane or another cylinder.
  **Recommended: yes,** since the exact cases cover most machined parts, and
  F-L7 is the first later task. If you want it inside, the phase grows by about
  three tasks and waits for task 33.

**About the proposals (section 9)**

- **F-QG. Which do you want, and where?** **Recommended:**
  - patterns, simple holes, splitting by a plane, thickening and headed holes
    (F-P1 to F-P5) in this phase;
  - ribs later; no operation for threads; wrap and emboss not planned.

  The rest are tracks.md's questions, and I agree with its recommendations: mass
  properties and queries (TR-6), mirror (TR-3), and basic tessellation with STL
  beside phase 4 (TR-7). On the last, what TR-7 proposes covers planes and
  cylinders. This phase's results also need cones, spheres and tori in it.

**About the order**

- **F-QH. A number for the phase.** **Recommended:** call it "the features
  phase" between 5 and 6, and give no number. Renumbering would break every
  reference to phases 6 and 7 in the documents. Alternative: make it phase 6,
  and move the feature tree to 7 and tessellation to 8.
- **F-QI. May planar chamfers start while phase 5 is still running?** They need
  parts of phase 5 but not the boolean itself (section 5). **Recommended: no,**
  unless review time is free: phase 5's first version matters more.
- **F-QJ. P5-54 earlier?** The check for crossing faces is later work in
  phase 5. **Recommended:** name it, with edges against spheres, cones and tori, as
  something this phase waits for, so that phase 5 isn't called done without it.

## 13. Contradictions and gaps found

Reported here and not edited, since the other files have their own owners.

- **design.md's non-goal on push-pull** against the agreed offset of faces
  (F-QD).
- **Q11's torus limit and G7** against ordinary fillets on shafts (F-QC).
- **P5-54 is later work,** after phase 5's first version, but every operation
  here needs it (F-QJ). It depends on P5-23 and P5-36 only, so it can come
  earlier.
- **No task intersects an edge with a sphere, cone or torus** (section 5).
- **Mirror has a recommendation (TR-3) and no task.** Mirrored patterns wait for
  it.
- **phase-5.md's prerequisite table, P5-8 and P5-30** did not follow tracks.md
  (wildcard labels; the ownership of S8 and S9). Fixed there: they
  use the real labels, and P5-8 is dropped.
- **phase-4.md said that no phase has fillets, offsets and shelling.** Fixed
  there: it points to this file, which is that phase once approved.
- **The notes list split and mirror as "mostly built from transforms and
  booleans".** Split is already P5-50. Mirror needs new work on shapes.
- **Opening a face with a rounded rim** can't give a wall of constant thickness
  that ends at the opening (section 3). Users will try it, so the error must say
  what to do.
- **The notes list thickening twice,** with shelling in the order of work and
  among the proposals. Here it is a proposal.

## 14. Wording for design.md and plan.md

For approval; nothing here has been applied. `text` blocks are today's words,
and `markdown` blocks the proposed ones.

### 14.1 design.md, Phasing

If design-changes.md 2.1 is approved, insert between its phase 5 and phase 6
bullets:

```markdown
- **Features phase — chamfers, fillets, offsets, shelling and draft.** Changes
  to an existing body. Needs phase 5's intersections, its splitting of edges and
  faces, and its check for faces that cross. Comes before the feature tree, so
  that the tree has real features to replay.
```

If 2.1 isn't approved, replace:

```text
- **Phase 4+ — construction operations, booleans, feature tree,
  tessellation/rendering.** Not decomposed yet. Boolean ops depend on
  phase 2; the feature tree can likely start in parallel.
```

```markdown
- **Phase 4+ — construction operations, booleans, features (chamfers, fillets,
  offsets, shelling, draft), feature tree, tessellation/rendering.** Roughly in
  that order. Not decomposed yet. Boolean ops depend on phase 2, and features depend
  on boolean ops; the feature tree can likely start in parallel.
```

### 14.2 design.md, a new section after "Boolean operations"

The sentences in **[[...]]** go in only if that question is answered as
recommended.

```markdown
## Features

Chamfers, fillets, offsets, shelling and draft change an existing solid. Each
returns a body that passes `validate()` and the geometric validity check and
doesn't cross itself, or a typed error. A call is all or nothing: there is no
partial result. Each error names the faces or edges concerned and, where it can
be computed, the largest size that fits.

**Two kinds of change.**

- **An edge becomes a face** (chamfer, fillet). The curves where the new face
  touches its neighbours are computed first, and the topology is rebuilt on the
  spot with Euler operators. Rejected: subtracting or adding a wedge with a
  boolean. A fillet touches its neighbours tangentially, and finding a tangent
  contact by intersection loses most of the precision that the closed form has.
- **Faces get new surfaces** (offset, draft, the inside of a shell). The topology
  stays. A sharp edge becomes the intersection of its two new surfaces; a smooth
  edge moves with its faces and isn't intersected again.

**Exact where the type exists.** A fillet is the envelope of a ball that rolls
along the edge. If the ball's centre runs along a line, the face is a `Cylinder`;
along a circle, a `Torus`; at a corner where it stands still, a `Sphere`. A
chamfer is a `Plane` or a `Cone` in the same cases. The offset of an analytic
surface is the same type with the same (u, v). Everything else is a spline fitted
to the caller's tolerance, or an error. Rejected: a surface type defined as the
offset of another, which would bring its own singular points into every
algorithm.

**What fits.** A change fits when what is left of each face is wider than the
guard band, 100x the tolerance; exactly 100x is refused. A face used up exactly
is an error of its own, until it is supported.

**Sharp by default.** Offsetting extends neighbours until they meet. Rounded
outside corners are a sharp offset followed by fillets.

**Shelling** offsets a copy of the body, keeps the opened faces in place, and
joins the two along the opening. The contact between them is known, so it isn't
searched for. With no opening, the result is a solid with a void.

**Draft** gives a face a stated angle to the pull direction, and keeps it where it
crosses the neutral plane. The angle is the result's, not an amount to turn by.

**Identity.** As for any operation (Storage and identity): a face that loses a
strip is a piece, with a new ID and its parent recorded. A new face records the
edge or vertex that it replaces, and the inside of a shell the outside.
[[F-QA: A face whose surface is moved, and that isn't split, keeps its ID.]]

**Stages.** First, edges and faces whose result is exact. Then faces that
disappear, harder corners, fitted blends, variable radius, and spline faces. Until
then each is a typed error.
```

### 14.3 design.md, Non-goals

Only if F-QD is answered as recommended:

```text
- Direct/synchronous modeling (push-pull on imported bodies)
```

```markdown
- Direct/synchronous modeling: recognising features in a body that has no
  history, or keeping relations between its faces as one is moved. Offsetting,
  drafting or filleting a chosen face or edge works on any valid body, imported
  or not
```

### 14.4 design.md, Geometry layer and crate layout

- If F-QC is answered as recommended, design-changes.md 2.9's bracketed sentence
  ends differently:

  ```markdown
  A torus's tube radius may reach or pass its ring radius only when its domain
  stays on the outer part, off the axis, so that it never touches itself.
  ```

- If F-QE is answered as recommended, add to the crate list, after `intersect`:

  ```markdown
  - (features phase) `blend` — offset surfaces and the surfaces of chamfers and
    fillets; over `construct` and `intersect`, and knows nothing of bodies
  ```

  and "then `kernel`" in 2.14's order becomes "then `blend`, then `kernel`".

### 14.5 plan.md, "Later phases (not yet decomposed)"

Insert between the phase 5 and phase 6 bullets:

```markdown
- **Features phase (after phase 5, before phase 6).** Chamfers, fillets, offsets,
  shelling and draft on existing bodies. Depends on phase 5's first version, its
  check for crossing faces, and cones, spheres and tori in the geometry
  track. Draft tasks
  are in [drafts/phase-features.md](drafts/phase-features.md), to be rechecked when
  phase 5 is done. [[F-QG: Also patterns, holes, splitting by a plane, and
  thickening a sheet.]]
```

The list then reads: phase 4, phase 5, features phase, phase 6, phase 7. No
existing phase changes its number (F-QH).

The wording for phase 7, and for tessellation earlier, is tracks.md's (section 6
and TR-7).
