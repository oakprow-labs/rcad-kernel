# Possible enhancements

Things that work today but could be better, and limits we know about. None of
these is a task yet, except where an entry says that plan.md has a task that
covers it. An item becomes a task only when the owner adds it to
[plan.md](plan.md), and one that changes the design needs a
[design.md](design.md) change first.

The [decisions log](adr/) records why each choice was made, and its
`Revisit:` lines say what would change it. This file collects the
improvements in one place, with the options weighed against each other.

Each entry gives what the limit is, when it would matter, the options with
the recommended one first, what it would cost, and where it came from.

## Topology

### Open boundaries and open meshes

**Limit.** Every edge has two halfedges, and each belongs to a face, so the
kernel cannot store a surface with a real boundary edge. An open surface is
built as a two-sided sheet instead. A mesh with a gap or a hole cannot be
stored at all.

**When it matters.** When importing meshes, and whenever
a body meant to be a solid has a gap.

**Options**

1. **Free halfedges plus a boundary test.** Recommended.
   - Allow a halfedge with no face, to mark a boundary edge.
   - A shell is closed exactly when it has no free halfedges. This is
     topological and exact, with no geometry and no tolerance.
   - `validate()` names the free edges, so a gap in a body meant to be a
     solid is reported where it is.
2. **Body kind flag (solid or sheet)**, set when the body is built, as
   Parasolid and ACIS do. It records intent, not fact: it cannot find a gap
   by itself. It is best combined with option 1, so that "solid with a free
   edge" is a fault.
3. **Paired faces.** A shell is open if every face has a twin with the same
   edges, the same surface and the opposite sense. It handles bent two-sided
   sheets, but not a mesh with a gap.
4. **Signed volume** of zero means a sheet. It needs a volume integral for
   every surface kind, plus a tolerance on "zero".

**Cost.** Option 1 changes the core rule that every halfedge has a face. That
means changes to design.md, the Euler operators, `validate()` and the record
format.

**Plan.** The shared tracks in plan.md take options 1 and 2 together: B1 to B4
add free halfedges, their operators and a body kind, B7 replaced the old
rule that called a shell open when its faces lay on one plane or one cylinder.
B1 is done: a halfedge's type can hold no face. B2 is done: a record can hold
a free halfedge, and `validate_structure()` checks the rules for one. B3's
`remove_face` makes one. B4 is done: a body has a kind, and `validate()`
reports a solid with a free edge, naming the edge of the first one in storage
order. A solid with a gap is no longer silent. The rest is not done.

**Source.** PR #81: the old rule called a shell open when all its faces
lay on one plane or one cylinder. B7 removed the rule: the kind and the
free halfedges decide. The refusal of a solid whose faces all lie on one
plane was part of STEP export and went with it (PR #328). `record()` saves
such a solid now and `from_record` loads it; `validate_geometry` refuses it
with `GeometricError::ShellUndecided`.

### Which shell a boundary cycle is counted in

**Limit.** The Euler-Poincaré check counts each free halfedge in the shell of
its twin's face, and each cycle of free halfedges in the shell of its first
halfedge in storage order. A cycle whose halfedges lie beside faces of two
shells is refused as `Fault::EulerPoincare` on a shell, not with a fault that
names the cycle. The body is invalid either way, so only the message is vague.

**When it matters.** When reading why a hand-built or imported open body was
refused.

**Options**

1. **Leave it.** Recommended: `remove_face` frees the halfedges of one face,
   so every cycle it makes lies beside faces of one shell, and only a
   hand-built or imported body can meet this.
2. **A fault for a cycle that crosses shells**, checked before the count. It
   costs one more pass over the free halfedges.

**Source.** PR #176 (B2 review).

### `cap_boundary` does not check its geometry

**Limit.** `cap_boundary` takes any surface and any p-curves, as long as there
is one for each halfedge of the cycle. Only `validate()` finds p-curves that
do not fit the boundary or a surface that does not hold it.

**When it matters.** When phase 5 builds caps from computed curves, and a
mistake would only show up later.

**Options**

1. **Keep it structural**, like the other operators, and call `validate()`
   after building. Recommended while every caller is a test.
2. **Check the p-curve ends against the vertices** in `cap_boundary`, with a
   new error.

**Source.** B3 part 2.

### A cap with holes, or a face added outward from a boundary

**Limit.** `cap_boundary` closes one boundary cycle with a face that has no
holes. No operator closes several cycles with one face, or adds a face beside
a free edge that leaves part of the boundary open.

**When it matters.** If a task needs to fill a boundary with an island in it,
or to grow a sheet edge by edge, as sewing or mesh import might.

**Options**

1. **A cap that also takes inner cycles**, when a feature needs one.
   Recommended.
2. **MEF-like operators on free corners**, which add one face at a time
   outward from a boundary.

**Source.** B3 part 2. The plan says no task needs faces added outward yet.

### Inverting one shell

**Limit.** `Body::invert` turns the whole body inside out. It cannot turn one
shell over, so a body with one wrongly oriented void shell, or one of two
solids that must be inverted alone, cannot be repaired by it.

**When it matters.** When import repair finds one shell of a body wound the
wrong way round, for example a hollow solid whose inner void shell comes in
facing outward. `validate_geometry` names a shell that faces inward (S9), and
`signed_shell_volume` gives the sign of each.

**Options**

1. **`invert_shell(shell)` beside `invert`.** Recommended. It applies the same
   rule to the faces, loops, halfedges, edges and vertices of that shell. An
   edge or vertex touching two shells needs a decision of its own, so the
   method refuses a shell that shares one.
2. **Split the shell into its own body, invert that, and put it back.** No new
   topology method, but it needs a split and a merge that do not exist and
   would give the entities new handles and IDs.

**Cost.** Option 1 is one method in `crates/topology/src/invert.rs` and is
additive. Option 2 needs two operators that are not planned.

**Source.** S1, part 1 (`Body::invert`).

### A boundary cannot touch itself at a vertex

**Limit.** B2 allows at most one free halfedge to start at a vertex, so
`remove_face` and `remove_faces` refuse, with `PinchedBoundary`, a removal
that would leave two: two holes that meet at a corner, or a boundary that
passes one vertex twice. `remove_face` also refuses a face with a hole, a seam,
an edge already free on its other side, or the only face of a shell, where
`remove_faces` with the same face succeeds.

**When it matters.** In phase 5, when a boolean removes faces whose boundary
meets another at a single vertex.

**Options**

1. **Allow a pinched vertex**, with a rule for which incoming and outgoing
   free halfedges link there, in B2's check and in the relinking of
   `remove_faces`. Recommended when a boolean needs it.
2. **Keep the refusal**, and have the caller split the faces first.

**Source.** B3 part 3.

### A sheet's front is not checked across faces

**Limit.** `validate()` has no check of its own that the faces of a sheet
agree on which side is the front. It follows from twins running opposite ways
and from each loop winding about the side its face's sense gives, so a loop
whose winding is skipped (a p-curve of an outside type, with no record) leaves
its face unjudged, as it does for a solid.

**When it matters.** When a sheet is built from faces whose senses may be
mixed, since nothing compares them across an edge.

**Options**

1. Keep it so (recommended): S8 judges every loop whose p-curves have records,
   so only an outside p-curve type leaves a face unjudged.
2. Compare normals across each edge. That is geometry, needs a tolerance, and
   fails at a crease.

**Source.** B4.

### Which free edge a solid's fault names

**Limit.** `Fault::FreeEdgeOnSolid` names one edge: that of the first free
halfedge in storage order. A solid with several gaps names one of them, and
after a save and load of a body whose slots were reused it can name another
edge than before.

**When it matters.** For a repair tool that wants every gap, or a caller that
compares the edge named before and after a reload.

**Options**

1. Keep it: a `ValidationError` is one fault at one entity, as for every other
   check, and the free halfedges are a walk away for whoever wants all of them
   (recommended).
2. Name the lowest stable ID: one `min_by_key` in `check_kind` in
   `crates/topology/src/validate.rs`. Stable across a reload, cheap.
3. A fault that lists every free edge: a larger error type, breaking.

**Source.** B4.

### An open solid loads, and stays a solid when opened

**Limit.** `from_record` loads the kind without checking it against the free
halfedges, and no operator reads or changes the kind, so `remove_face` on a
solid leaves a solid that fails `validate()` until the caller sets it to a
sheet.

**When it matters.** When import repair lands, or when an operation opens a
body on purpose and should hand back a sheet.

**Options**

1. Keep it: the kind is stated by the caller, never inferred (recommended).
2. Check the kind in `from_record` (`crates/topology/src/record.rs`). Cheap,
   but it refuses half-built and broken solids that repair needs to load.
3. Let an operator that opens a body set the kind it returns. A change to each
   operator's contract.

**Source.** B4.

### `BodyKind` has no wire or compound

**Limit.** A body is a solid or a sheet. design.md has no wire body and no
compound, so `BodyKind` has neither.

**When it matters.** When a task needs a body of edges only, or a body that is
part solid and part sheet.

**Option.** Add a variant. `BodyKind` is non-exhaustive, so that is not
breaking.

**Source.** B4.

### A signed area refuses some real thin loops

**Limit.** `validate()` judges a loop of lines, arcs, ellipse arcs and splines by
its signed area, and refuses it with `Fault::LoopTooThin` when the area is no larger
than its bound on rounding. A real loop thinner than that bound is refused,
though its direction is not in doubt. The bound is conservative: it counts the
rounding of every step, and for an arc it carries the error of `sin`, taken as
one ulp. A spline whose area cannot be had at all (overflow, or weights too far
apart) is refused the same way.

**When it matters.** A mixed loop whose area is within about 1e-15 of the sum of
its pieces' absolute areas, such as a lens of two very large arcs.

**Options**

1. Compute the polygon part exactly, with expansion arithmetic, and keep the
   bound for the arcs only (recommended).
2. Interval arithmetic for the arcs, as the bound there is the loose part.

**Source.** PR #247 (S8a).

### Self-intersecting loops

**Limit.** The winding rule (`orient2d` at the lowest corner) gives an answer
for a bow-tie loop, but the answer means nothing.

**Option.** A separate check that a loop does not cross itself. That needs
segment intersection, which phase 5 brings. S3 in plan.md leaves the check
out for that reason.

**Source.** Stress test of the phase 2 freeze, against PR #75.

### Checking loaded records in full

**Limit.** `from_record` runs only `validate_structure()`, not the winding
check, so a loaded file with wrong winding loads without error.

**Option.** Run `validate()` once every shape kind in a record can be checked,
or add an option for a strict load.

**Source.** PR #73.

### Coincidence check on a dense cluster of distinct vertices

**Limit.** `validate_structure()` decides coincidence pair by pair, so k
distinct vertices all within the tolerance of each other cost about k^2 exact
comparisons: 16000 take about 2 s in release. Vertices at the same position
cost one, and spread-out vertices a constant each, unless a coordinate over
twice the tolerance overflows an `f64` (about 1e303 mm at the default): those
share one grid cell, and 2000 take about 5 s.

**When it matters.** A crafted or degenerate record with tens of thousands of
distinct vertices packed inside one tolerance, which no modelling operation
produces; `from_record` pays the same cost.

**Option.** Accept a cluster as one clique without comparing its pairs when a
bound proves its diameter under the tolerance, decided exactly (for example
the exact distance between opposite corners of its bounding box). Otherwise,
cap the vertices per grid cell in `from_record` and refuse the record.

**Source.** Stress test of the topology freeze (coincidence speed fix).

### The coincidence grid is as wide as the loosest vertex

**Limit.** `check_coincidence` finds the neighbours of a vertex in a grid of
cells twice as wide as the largest tolerance of any vertex in the body. One
vertex stored at the growth limit, 10 times the session's, makes the cells 10
times as wide on each axis, so a query near a tight vertex visits up to about
1000 times as many candidates as with one tolerance. Each candidate costs one
exact comparison. The answers do not change; only the time.

**When it matters.** A body with one loose vertex among very many tight ones
packed within a few tolerances of each other. Imported bodies, with the import
tolerance on every vertex, have equal values and do not pay for it. A test
with one loose vertex among 2000 tight ones runs in well under a second.

**Options**

1. **One grid for each distinct tolerance value**, queried for each. Recommended
   when it is needed: each grid is as wide as its own tolerance, and the
   queries from a vertex are as wide as the larger of the two.
2. **Leave it.** The growth limit bounds the factor, and a loose vertex is rare.

**Source.** T2 (part 2).

### The genus operator works within one shell

**Limit.** `kill_face_make_handle` and `make_face_kill_handle` refuse faces of
different shells (`DifferentShells`) and a hole whose removal would leave the
shell in two parts (`ShellWouldSplit`). Mäntylä's KFMRH joins the two shells
instead and leaves the genus unchanged; no operator here joins shells or splits
one except `remove_faces`, which splits, and `sew_edges` (P5-7), which joins
them along an edge, not through a face.

**When it matters.** When sewing, or P5-1's counting, needs to join two shells
through a face.

**Options.**
1. A second pair of operators in `genus.rs` that joins and splits shells. Cheap,
   and nothing changes for callers of the first pair. Recommended.
2. A flag on the existing pair. It would widen operators whose names say
   "handle", which is right only when the shell count stays the same.

**Source.** P4-20.

### Sewing cannot tell that two halfedges run the same way

**Limit.** `sew_edges` compares nothing by position, so it cannot see the
direction of the halfedges it is given. It refuses a same-way pairing
(`HalfEdgesRunSameWay`) only when a survivor names `gone`'s vertex at the wrong
end. A caller who pairs two halfedges that really run the same way, and names
`keep`'s own two vertices, gets a valid structure with P sewn to the far end of
`gone`: a twisted seam in the geometry.

**When it matters.** When a caller pairs halfedges from its own data, as the
imprint and sewing stages of phase 5 will, and could pass them the wrong way
round.

**Options**

1. **Check in the caller**, which knows its geometry: compare the ends of the
   two curves before sewing. Recommended: it keeps the operator free of
   positions, as the plan asks.
2. **A checked sew beside this one**, which compares the ends of the curves, or
   their directions, within tolerance and refuses a mismatch. The present
   operator stays as it is.

**Source.** P5-7, part 1 (`Body::sew_edges`).

### No call sews a run of edge pairs

**Limit.** `sew_edges` sews one pair of free halfedges. Joining two
boundaries along a run of edges, such as an imprint's seam, takes one call per
pair, and the caller walks both cycles, pairs each halfedge with the one across
and names the survivors every time. A failure part way leaves the run half
sewn, since each call is all-or-nothing on its own only.

**When it matters.** When phase 5's sewing stage joins whole free cycles along
each imprint, as the P5-1 trial in `sew_or_count` does with a loop, and when
import repair sews a seam of many edges.

**Options**

1. **A zip helper beside `sew_edges`**, which takes a first pair and the number
   of pairs, walks `keep` forward and `gone` backward along their cycles, keeps
   the vertices on `keep`'s side, checks every pair before changing anything,
   and returns the sewn halfedges. Recommended: one call for one seam, and the
   walk and pairing rule are written once. Cost: a new public operator, whose
   name and arguments go to the owner, and a check that the two runs do not
   meet part way.
2. **Leave the loop to callers**, as the trial does. Nothing new, but each
   caller repeats the walk, and a run that fails part way is theirs to undo.
3. **A batch `sew_edges`** taking a list of (keep, gone, survivors). It checks
   the whole list first, but the caller still pairs every halfedge.

**Source.** P5-7, part 3 (PR 310).

### No test body has a hole right through it

**Limit.** `test-bodies` builds a block with a blind hole, not a through hole.
Tests of `kernel` get a solid of any genus from `extrude_solid` (P4-23). Tests of
the crates below it cannot use that, since `kernel` is above them.

**When it matters.** When a test of `topology` or `intersect` needs a solid of
genus 1, or a test of `kernel` needs one that `extrude_solid` did not make.

**Option.** The genus operator exists (`kill_face_make_handle`, P4-20), so
`test-bodies` can build one as it builds the blind hole, with one more step.

**Source.** Task S2, and P4-23.

### A free side of a split edge still takes a p-curve

**Limit.** `split_edge_make_vertex` and `join_edges_kill_vertex` take an
`EdgeGeometry` for each new edge, which always has both p-curves. On a free
side the p-curve given is not used, so a caller must pass a placeholder that
is silently dropped.

**When it matters.** When callers find the placeholder confusing, or pass a
real p-curve and expect it kept on a side that has no face.

**Options**

1. **Leave it, documented.** Recommended while every caller has both
   p-curves at hand (P5-24 splits edges of whole faces).
2. **Optional p-curves in a new geometry type** for these operators. A new
   public type, and two ways to describe an edge's geometry.
3. **Refuse a free side unless its p-curve is a marker value.** Clumsy, and
   still a placeholder.

**Source.** PR #301 (task P5-5).

## Split edges: a cut takes the first position it meets and checks only its own place

**What.** Four limits of `split_edges`, which cuts the edges of one operand of a boolean at its new vertices.
- Two cuts of one edge strictly within the tolerance of each other make one vertex, at the position and with the stored tolerance of the one with the lower parameter. It may not cover the other's position. `new_vertices` joins such points before this step, so it does not give them.
- A vertex is taken to be at an end of an edge only where it is within the tolerance of the end vertex. An edge that leaves its own end and comes back to it within the tolerance is refused there (`ThroughEnd`), and not cut into a loop at that vertex.
- The body is not run through `validate` or the geometric check after the cuts, and the errors of this step are the crate's own, not a `BooleanFault`: `kernel::boolean` tells them as `Unsolved`, and checks its result with `validate_geometry`.
- Whether a cut is at an end does not count the edge's own stored tolerance. On an edge that stores more than its end vertices, a position beside an end, off it by their tolerance or more and within the edge's, is cut and not taken as the end. The call then fails where the piece would be too short, with a wrapped `GeometryError`: `InvalidParameterRange` for a cut at the end's parameter, `ExtentBelowTolerance` for one that would leave a piece shorter than the tolerance. The operand is unchanged.

**When it matters.** The first, for a caller that makes new vertices without joining them. The second, for an operand with an edge that touches its own end. The third, for a caller of the public boolean that wants to know what went wrong. The fourth, for an operand with loose edges between tighter vertices.

**Options**
1. **Leave them.** Recommended: the joining of P5-22 rules out the first, the second is an operand that touches itself, and P5-29 checks the result of a boolean as a whole.
2. **Loosen the vertex of two close cuts** to cover both, with the growth limit as P5-22 has it.
3. **Check each operand after its cuts.** It costs a geometric check of a body that is thrown away after the faces are split.
4. **Widen the end test by the edge's tolerance**, for the fourth. It would take as the end a position farther from the vertex than its tolerance covers, so the vertex would have to be loosened too.

**Source.** P5-24 (`crates/kernel/src/split_edges.rs`).

## Split faces: what is refused, and what is only checked at the ends of an arc

**What.** Seven limits of `arc_edges` and `split_faces`, the step of a boolean that splits the faces of one operand along the new arcs.
- Some faces are refused because nothing tells for certain what belongs where. `FaceHasHoles`: a hole that no chain touches and the new piece are strictly closer than the tolerance at a corner, or the middle of an edge, of either, or cross with no vertex there. `EndsApart`: the same for a curve that is closed inside the face and the outer loop. `SidesUnclear`: an arc parts the loop of a hole, or closes a curve inside the face, and the signed areas in (u, v) do not tell which part is the hole. That is so if a p-curve is not a line, a circle, an ellipse or a spline, if the curve is about as thin as the gaps between its p-curves at the corners, or if it goes round a cylinder and no vertex says that it meets the seam. `ClosedAtCorner`: one arc leaves a corner and comes back to it in one direction.
- Two loops that come closer than the tolerance between those places, and do not cross, are taken as apart with no error. The steps before this one report such a contact (`TangentContact`, `EdgeOnFace`). So is a chain from the outer loop back to it that comes that close to the outer loop between its ends, at any place, and one from a hole back to that hole. Arcs that cross each other or themselves with no vertex there are split with no error too, if they are in one chain or in two that share a vertex. The step before this one makes no such arcs.
- The corner that an arc goes into is found from its direction at the vertex alone. A curve that leaves along an edge and then bends away from it is a `TangentContact`, although its bend would tell which side it is on. One that leaves at an angle just over the angular tolerance, with its end off the vertex by up to the tolerance, can cross that edge beside the vertex. The two are then within about the tolerance of each other there, and nothing reports it.
- A p-curve is held inside its surface's domain at its two ends. One that leaves the domain between them is not found here.
- Where a face is split along fitted p-curves, their ends meet at a corner only within the tolerance. The areas of the pieces then add up to the face's within about the tolerance times the length of the arcs: at a tolerance of 2^-10, up to 4e-3 mm² in a sweep of faces of about 100 mm².
- An arc that runs past the end of its closed curve is made for circles, ellipses and closed splines, `UnsupportedCurve` otherwise. A closed spline is run on where its domain is a full turn, its p-curves are lines, circles, ellipses or splines of a full turn, and the two parts of each spline are strictly closer than the tolerance where they are joined. The body is not run through `validate` or the geometric check, and the errors are the crate's own.
- A curve that is closed inside a face starts from an edge to the first corner of the outer loop, and is `CornerHasMarker` if that corner is a pole. A whole ball has no other corner. On such a face an arc from a hole back to it would be `EndsApart`: the test for two loops that cross looks for the nearest point of the surface at the start of the outer loop, and a pole has no single one.

**When it matters.** The first, for a new kind of p-curve, a face on a closed surface with no seam, and a sharp drop-shaped curve. The second, for a caller that makes arcs without those steps. The third, for bodies that nearly touch. The fourth, for an arc that grazes the edge of a patch. The fifth, for a caller that compares areas more closely than the tolerance. The sixth, for a closed curve of another kind, or a fitted one whose ends are the tolerance or more apart. The seventh, when booleans take more than planes and cylinders.

**Options**
1. **Leave them.** Recommended: no body that the kernel can make and intersect today is known to meet the first, the second or the seventh. P5-30 runs both checks on the result of a boolean, and they find a loop that winds wrongly and a p-curve outside its domain at their samples.
2. **Compare the curvatures of two curves with one direction**, for the third and for `ClosedAtCorner`. P5-41 needs it for tangent contacts.
3. **Bound a p-curve between its ends**, for the fourth.
4. **Measure the least distance between two loops**, for the second.
5. **Start from a corner with no marker, or take the marker off and put it back**, and measure the crossing at the new loop, for the seventh.

**Cost.** Option 2 changes `crates/kernel/src/split_faces/corner.rs`. Option 3 needs a box of a p-curve, which `Curve2` does not have. Option 4 needs the distance between two curves, which `intersect` does not give. Option 5 changes `start_inside` in `crates/kernel/src/split_faces/pieces.rs` and a call in `crates/kernel/src/split_faces.rs`.

**Source.** P5-25, P5-26 and P5-34 (`crates/kernel/src/arc_edges.rs`, `crates/kernel/src/split_faces.rs`, `crates/kernel/src/split_faces/pieces.rs`).

## A rim on a cap as tight as the circle can be refused for the last bit of a sine

**What.** `rim_on_cap` can answer `OffPatch` for a circle that runs on a cap whose domain is no wider than the circle needs, within the tolerance. With the sines changed in their last bit as one maths library differs from another (seed 1 of the shim used to try this), `arc_edges::tests::a_clockwise_rim_that_would_leave_a_tight_cap_is_drawn_as_the_cap_has_it` fails with it; with seeds 0, 2 and 3 it passes.

**When it matters.** On a platform whose sines round as seed 1 has them: that test fails, and the boolean there refuses what another platform answers.

**Options**
1. **Find the comparison that the last bit decides and give it the tolerance's room.** Recommended.
2. Leave it: the refusal hands the operands back.

**Cost.** Nothing is wrong in a result. The cause was not looked into.

**Source.** Met in P5-41, part 3, which does not change `arc_edges`.

## Rims joined into one edge: how close the stored gap is

**What.** Two limits of the gap that `arc_edges` stores for an edge along the rims of both operands, and of the older one for a circle or an ellipse on a plane.
- On a wall, the gap is a bound that takes the distance across the axis over a whole turn, whatever the arc. On a very short arc it can be many times the true gap: in random cases more than a hundred times, for arcs of a few hundredths of a radian.
- On a plane, a circle or ellipse that follows the other curve is measured at its ends and where the curve turns in height. For a tilted curve whose centre is off the plane, the largest gap is a little beside those places: in random cases it was up to about a millionth of itself over the stored one, at gaps of a few hundredths of the radius.

**When it matters.** The first, for short arcs whose gap is near the tolerance or the growth limit. The second, where an entity's tolerance must hold the gap to the last digits.

**Options**
1. **Leave them.** Recommended: the first only stores more than it needs, and the second is far under the gaps that the tolerance is for.
2. **Take the distance across the axis at the arc's own places**, for the first: its ends and where it turns.
3. **Add the second-order part to the stored value**, for the second, from the half axes of what is left of the curve in the plane.

**Cost.** Small, in `pcurve_on_wall` and `pcurve_on_plane` in `crates/kernel/src/arc_edges.rs`. Option 3 changes stored tolerances of booleans that answer now.

**Source.** P5-39 (`crates/kernel/src/arc_edges.rs`).

## Groups of faces: thin and small ones are refused, and the search for a point in one is limited

**What.** `face_groups`, the step of a boolean that finds the connected groups of faces of an operand and two points well inside each, refuses a group with `NoInsidePoint` where it does not find them.
- A point has to be 16 tolerances (`>=`) from every edge and vertex of its face, or 16 of those that the edge or the vertex stores. A strip under 32 tolerances wide has no such point, nor has one under 320 if its edges store the most that they may, which is over the 100 tolerances that features have to be apart. One larger face in the group is enough, as a second point can be on the same face.
- A point is as far from each new vertex where the other body touches its face and no arc runs, such as a corner that rests on it. A face with no room beside such places gives no point. Every piece of a split face keeps away from all the places of that face.
- A face alone in its group needs room for two points 16 tolerances apart: a disc of 32 tolerances in radius has it, and one of 20 does not.
- The search looks at 4096 places of a face at most. A strip that is over about a thousand times as long as it is wide, and not along `u` or `v`, may be given up although it has such a point.
- Only planes and cylinders are searched. A face on another surface is `UnsupportedSurface`, as it is in the steps before.
- Every face of a group is measured to find the largest, though two points are enough.

**When it matters.** The first and the fourth, for a boolean that leaves nothing but slivers on one side, such as a cut that takes a skin off a large body at a slant. The second, where the other body rests on a face with little room to spare, or in so many places that none is left beside them: a square face of 64 tolerances that is touched in its middle by a vertex that stores two has no point. The last, for a body with thousands of faces.

**Options**
1. **Leave it.** Recommended: it is an error that names the faces, and a group of the size of a real feature has a larger face.
2. **Start the search from the middles of chords across the face** as well as from the middle of its box. It finds a point of any long strip at once.
3. **Ask for less from a loose edge**, for example its own tolerance and 16 of the session's.
4. **Stop at the first two faces that are large enough**, for the last.

**Cost.** Each is a few lines in `crates/kernel/src/face_groups/inside.rs` or `crates/kernel/src/face_groups.rs`.

**Source.** P5-28 (`crates/kernel/src/face_groups.rs`, `crates/kernel/src/face_groups/inside.rs`), and part of P5-37 for the places that are touched.

## Choosing the faces a boolean keeps: two points speak for a whole group

**What.** `choose_groups`, the step of a boolean that places each group of faces against the other operand, has four limits.
- It asks about two points of a group. If the steps before lose a crossing with all its arcs (see "New arcs" below), the other body comes through the group, and that is noticed only if one of the two points is on the other side. If not, the whole group is kept or dropped with no error.
- Faces of the two operands that lie on one another are known from the contacts round them. A point on such a face is taken only for a listed pair, and `touching_contacts` refuses the pairs that are not solved, such as walls on one another that are not one cylinder.
- A point that is on the other operand, or that no ray places, is an error at once. No other point of the group is tried. A point well inside its group is on the other operand where that passes under the tolerance along the face, such as a sheet that crosses the face at under about 4 degrees.
- A face of the other operand on a surface other than a plane or a cylinder mostly makes it `UnsupportedSurface`, as the entry on a point in a solid says.

**When it matters.** The first, for a boolean of two bodies that graze each other. The third, for faces that meet at a very small angle.

**Options**
1. **Leave it.** Recommended: the first belongs to the step that loses the crossing, and the check of the finished body (P5-30) is a second net.
2. **Ask about a point of every face of a group.** It finds more of the first, for the cost of a ray for each face.
3. **Try further points of the group** where one is on the other operand or is not placed.

**Cost.** Options 2 and 3 are a few lines each in `crates/kernel/src/face_groups/choose.rs`, and a search in `inside.rs` that gives more than two points.

**Source.** P5-28 (`crates/kernel/src/face_groups/choose.rs`).

## The check before a boolean returns: what it does not tell

**What.** `checked`, the last step of a boolean, gives a result only if it passes `validate_geometry`. It has four limits.
- Every shell that is inside out is called the wall of a cavity, `VoidResult`. It does not look at where the shells are, so a fault of an earlier step that turned a whole lump inside out would be called the same.
- Shells are judged in the order they are stored, and the first that does not pass is told. A result with a cavity and with a shell of unknown way out can be told as either.
- A result with next to no thickness, or with a spline whose weights are far apart, can be refused though it is good, as "A good solid can be undecided if a spline has weights far apart" has it for `validate_geometry`.
- It does not find faces that cross each other, or shells that do. `validate_geometry` does not.

**When it matters.** The first and the last, only where an earlier step is wrong.

**Options**
1. **Leave them.** Recommended until cavities are modelled.
2. **Judge every shell by itself** and tell a cavity first. A few lines, and each volume is worked out twice where a result is refused.
3. **Ask whether a shell that is inside out is inside another** before it is called a cavity. That is P5-47's ground.

**Cost.** Option 2 is small, in `crates/kernel/src/boolean/run.rs`.

**Source.** P5-30 (`crates/kernel/src/boolean/run.rs`).

## The public boolean: what its errors do not tell

**What.** Three limits of the errors of `kernel::boolean`.
- `Unsolved` is told both for a near miss at the tolerance and for a fault of the kernel. A caller cannot tell which.
- Its `at` is empty where the failed step names no entity, and leaves out what splitting made, which is of neither operand.
- An edge on a curve type of the caller's own is not solved. Where the step that intersects it with a face meets it, that is `UnsupportedPair` with both names. Where another step meets it first, placing a point on a face that it bounds, it is `Unsolved` with no names. So with such a body the fault and the names can depend on which operand it is: a box with such a diagonal on a face has it named where it is the first operand of a union with another box, and not where it is the second.

**When it matters.** The first, for a caller that would repair its input. The second, for one that marks the place in a drawing. The last, for one that writes its own curve types.

**Options**
1. **Leave them.** Recommended: each needs the step that fails to say more.
2. **Give each near miss a fault of its own,** as P5-41 to P5-43 take the cases.
3. **Name the operand entity that a piece is of.** The split steps know it.
4. **Tell an unsupported curve as `UnsupportedPair` from every step that meets it,** with the edge or face that the step holds.

**Cost.** Option 2 is in the step of each case. Option 3 is small, in `crates/kernel/src/boolean.rs`. Option 4 is in each step that locates a point.

**Source.** PR #465.

## Boxes end to end: what the tests leave out

**What.** The tests of `run` with boxes (`crates/kernel/src/assemble/tests/end_to_end.rs`) have four limits, and one of `run` itself showed in their review.
- All 1267 pairs in which the boxes touch are answered: 7370 of the 7602 calls give a body, and 232, the unions of the 116 that share a corner or part of an edge line, are `NonManifoldResult`.
- A body that is sunk under the tolerance into a face of another is joined to it as if it stood on it, so their intersection is empty, though they share a part thinner than the tolerance.
- The independent measure of volume and area (P5-9) is slow in a debug build, so only about one round trip in 32 uses it. The others compare the kernel's own volume and area of the body before and after.
- They work at one tolerance, 2⁻¹⁰ mm, not the default of `BooleanOptions`, and their smallest gap is 128 tolerances. What happens near the guard band is left to the tests of the steps.
- Turned boxes are at three seeded placements, one for each of the units 0.125, 1 and 1000 mm, and touching ones at one of them. Both boxes of a pair are turned together: boxes at an angle to each other are left to P5-35.
- Where a face is exactly one tolerance from the plane of a face of the other box, `run` can return `RunError::Failed`, with `MidpointOnBoundary` or `EndWithoutVertex` of the step that finds the arcs, and not a `BooleanFault` of that step's own; `kernel::boolean` tells either as `Unsolved`. It is a typed refusal that hands the operands back, not a wrong body.

**When it matters.** The last, for a caller that wants to say what is wrong. The second, for a caller that asks what two such bodies share. The others, only if a fault hides where the tests do not look.

**Options**
1. **Leave it.** Recommended: P5-35 takes random pairs, and P5-40 all 2197 with their answers.
2. **Measure every loaded body,** once the measure is fast enough, or in the release run of CI only.

**Cost.** Option 2 is one constant, `MEASURED`, and some minutes of test time in a debug build.

**Source.** P5-32.

## Edges in a face that only touch it: what is still refused

**What.** `run` goes on with an edge that lies in the plane or cylinder of a face and reaches the face only at points where `intersect_curve_curve` finds it meeting the edges around it, at the tolerance of the call, or runs along the face in a stretch that is judged as a contact: a straight one, a circle or ellipse in a flat face, or a circle in a wall or along a circle edge of it. Everything else is `EdgeOnFace`, and some of that is more cautious than it needs to be.
- A contact that a stored tolerance alone makes, as at a loose corner or edge, is refused, though it is a single point.
- So is an edge that leans on an edge of the face at so small an angle that the meeting found is the tolerance or more from where the two were seen to be near, and a pair of curves that `intersect_curve_curve` cannot intersect.
- A rim that touches an edge at a point gets past this check, and is then refused as `TangentContact` where the walls of the two bodies touch there.
- Flat-sided bodies get past it too and can be refused later: as `AmbiguousVertices` or `GuardBandViolation` where the contact is a little off exact, and as `Unsolved` where no point inside a piece of a face is found (`NoInsidePoint`). The last happens on exact input: with units of 0.5 mm, the prism on the triangle (5,6,4), (3,3,4), (6,4,4) swept by (0,0,2) against the one on (1,2,4), (5,1,4), (3,3,4), (4,7,4) swept by (2,-2,1), at a tolerance of 2^-10 mm.

**When it matters.** The first two, for bodies with loose entities or faces at a slight angle, and the last, for bodies that touch corner to face or edge. Nothing is wrong: the call hands the operands back.

**Options.**
1. **Leave them.** Recommended: a refusal costs little, and a contact read wrongly would make a wrong body.
2. Judge a loose contact at the stored tolerance, which needs the later steps to take the same vertex.

**Source.** P5-37, the point contacts.

## Contacts along edges: some curved and crossing ones are refused, and some straight ones are not found

**What.** `edge_contacts` finds the stretches where a straight edge runs along a face or an edge of the other body, where a circle or ellipse edge runs in a flat face of it, and where a circle edge runs in a cylinder's wall of it or along a circle edge of it. The boolean takes those where the two bodies only touch, those where faces are on one plane, and those where they cross along an edge of one inside a face of the other or on an edge of it. It has these limits.
- A curved edge along an edge of the other body that is not a circle on a circle, a rim that lies in a cylinder's wall, but where that wall and one of the rim's own are one, and a spline edge are `EdgeOnFace`. That takes in two walls of one radius that cross along an ellipse in the plane that mirrors them, as at a mitred pipe joint. A rim in a wall is found and labelled before it is refused: as one of two walls on one another, or, where its own wall leans away from the other's, because labels taken at the rim do not say how the walls go on. In a sweep without that second check, 24 of about 26,300 calls gave a body or `NonManifoldResult` for such a pair.
- A tilted rim whose far side is a rounding under the tolerance can be refused.
- A stretch is found between two new vertices whose middle is within the tolerance of the other body. An edge that leans off a face and is the tolerance or more from it at that middle has no contact, though it is within the tolerance for some way from one end.
- A contact that a stored tolerance alone makes is `EdgeOnFace` where it is a stretch. Where the edges share only a point, it gives no contact and the step that finds the vertices judges it as before.
- Two faces overlap if they are less than the tolerance apart all over the part they share. A face with a second shared part, away from the contact, where they are farther apart is not taken to overlap. A curved side of a face is followed by 32 straight pieces.
- Flush faces that are slightly tilted are often `TangentContact` from the step that finds the vertices, as in the boolean of today, and not `EdgeOnFace`.
- Where the bodies cross along an edge of each and a face at the contact is a cylinder's wall, the two edges must run along each other within the angular tolerance, or the call is `EdgeOnFace`. This is more cautious than it needs to be. In a random sweep, taking the leaning ones too gave no wrong body, answered about 5,800 more calls and turned about 400 from `EdgeOnFace` into `Unsolved`.
- A crossing along an edge of each is `EdgeOnFace` where one edge is not cut at an end of the stretch: the two are within the tolerance at the middle and part before the end. Near the tolerance the order of the two operands can also decide between a body and `Unsolved`, as was seen in a random sweep for a half drum and a prism whose edges were about that far off and leaning.
- A stretch where the bodies cross that is shorter than the guard band is often `EdgeOnFace`, as where one edge ends just past the start of the other.
- A straight edge that the bodies cross along is `EdgeOnFace` if it leans across the face by the angular tolerance or more and that face, or one beside the edge, is a cylinder's wall. The lines in which the faces cross then leave the edge, and were seen to be `Unsolved` from a lean of a small part of the tolerance.
- A crossing edge that runs along a cylinder's wall, or in a face beside one, can be `Unsolved`: where the faces meet at a few degrees (`OddVertex`), and where the edge is near the tolerance off the face, at a rim or a seam (`EndsApart`, `EndWithoutVertex`). Rarely it is `MidpointOnBoundary`, `NoInsidePoint`, or a `TangentContact` at a shallow angle.
- Where a face meets the other's face further than the guard band from the contact, as with faces at under about a hundredth of a radian, the call is `EdgeOnFace`.
- Where the faces that cross a contact are drawn away from the edge, but by less than the guard band, they are taken to be the contact. A cylinder's wall with two lines that near the edge is judged by the nearer one. Where a face beside an edge that touches a wall meets the wall again within the guard band, the call can be `Unsolved` and name nothing.
- Faces that lie nearly on one another, where an edge leaves the carrier of a face with no vertex there, can be `Unsolved`: the piece is no contact, and the point that places a group can then fall on the other body.
- A sloping face that meets a face of the other about one tolerance from a contact can be `Unsolved` too, on turned bodies.
- Whether the walls of two nearly equal cylinders are taken to overlap can depend on the order of the two. It was seen in a direct call of `overlapping`. No call of `edge_contacts` or of a boolean is known to differ.
- Two walls are one surface if their cylinders are less than the tolerance apart over the heights that both have (`walls_are_one`). That is taken over the whole turn, also where a wall goes round a part of it. Two walls with short arcs and badly placed centres can be near one another all over the part they share and still not be one. A boolean asks this of walls that lie on one another; those that are near and not one are `EdgeOnFace`.
- The four directions at a contact are square to the tangent of one of the two bodies, so which body gives it can matter. It was seen in a direct call, with an edge turned a little in the plane of a face and tilted by the tolerance. No public call is known to differ.

**When it matters.** The first, for pipes joined at a mitre, and for spline edges along edges. The second, for faces at a slight angle. The third, for bodies with loose edges. The fourth, for a face that is bent round or has arms. The fifth, for a caller who reads the kind of the refusal. The sixth, for edges on a wall that are turned against each other by very little, the next two, for edges near the tolerance apart or very short stretches, the next, for drums tilted very slightly, the one after, for faces at shallow angles and edges a tolerance out, the next two, for faces at very flat angles, then for faces that are nearly flush, for bodies with faces about one tolerance from a contact, for walls of two nearly equal cylinders, for short arcs in imported parts whose centres are badly known, and the last, for edges both turned and tilted against each other by very little.

**Options.**
1. **Keep them refused,** and take the slanted and wavy edges in shared walls as a task of their own (see "Walls on one cylinder: what is still refused"). Recommended.
2. Cut an edge where it leaves the tolerance of a face, so that the part that is within it is a contact.
3. Compare two walls only over the angles that both have. It is a change inside `walls_apart` (`crates/kernel/src/edge_contacts/walls.rs`).

**Source.** P5-37, the contacts along edges, and P5-39, when two walls are one.

## Slivers that are not taken to overlap

**What.** `overlapping` asks that two faces leave a contact in directions strictly within 60 degrees of one another. Planes at 60 to 90 degrees are within the tolerance of one another only within 1.2 tolerances of the line in which they cross, so a face that is so narrow is not taken to be on such a face. No body that reaches this is known.

**When it matters.** For bodies with faces about as narrow as the tolerance.

**Options.**
1. **Leave it** until a case is found. Recommended.
2. Compare a place inside the shared part and set no limit on the angle.

**Source.** The fix for faces at a right angle, after P5-38, part 1.

## Booleans still halve every curved p-curve all round

**What.** A boolean flattens the p-curves of a face with no point to stay clear of, so every curved one is halved all round to half the tolerance. On obliquely cut drums and drums drilled across at 1000 mm per unit this was 9.7 of 33 s of boolean time in a smaller timed sample. Placing a point on a drum drilled across still takes about 2.8 ms there (3.7 s over 1,306 points), nearly all of it (3.6 s) measuring the point against the spline edges.

**Measured.** `locate_in_face` halves a circle, an ellipse or a spline p-curve only next to the point. For splines, on obliquely cut drums, drums drilled across and lofts, with the same answers byte for byte (6,192 boolean calls and 297,561 point queries, release build, shared machine), total time before and after was:

| mm per unit | point queries | booleans |
|---|---|---|
| 1 | 62 s, 32 s | 122 s, 110 s |
| 30 | 173 s, 35 s | 262 s, 200 s |
| 1000 | 447 s, 36 s | 646 s, 466 s |

At 1000 mm per unit a query on an obliquely cut drum fell from 3 to 5.5 ms to about 0.012 ms. For round rims on flat faces the slowest boolean of a sweep of 20,392 calls fell from 65 s to 0.2 s.

**When it matters.** For many booleans on large bodies with curved faces. The answers are right.

**Options.**
1. **Time the rest of a boolean first.** Recommended: flattening is less than a third of the time measured.
2. Flatten only where the other loop or the points asked about are near, or keep the pieces of a face between calls.

**Source.** P5-38, curved edges in flat faces; PR #512 and PR #514.

## Flush faces: what is left

**What.** What a boolean of bodies with flat faces on one plane leaves (P5-38).
- The faces of one plane in a result are not joined: the outline of each overlap stays as edges. P5-53 is the separate operation.
- With the operands swapped, an edge of the second body that is drawn inside a face of the first, and its ends, have other IDs. The shape is the same.
- Drums of one radius stacked with their axes more than the tolerance and only a few of them apart can be answered, where the direction of the offset leaves no rim contact. The result has the right volume and passes `validate_geometry`, but has slivers on the caps, and a further boolean across the joint can be `Unsolved`: it was in 75 of 90 such unions joined with a box, the other 15 being `GuardBandViolation` (axes 1.5 tolerances apart). Such pairs were answered before drums were joined. Stacked drums whose radii or axes differ by less than the tolerance are joined, but a further boolean whose flat face cuts the wall at the joint at a lean can be `Unsolved`. With radius 2, joined with a box whose side is at x = 1.8, all of 8 seams failed for radii 0.5 tolerances apart or for axes 0.75 of it apart along x; with radii 0.98 of it apart they also failed at x = 1.2 and 0.62. Drums in line and of one radius were answered in all of these. Such a further boolean can also be `Unsolved` after a second drum that is tilted by about 0.98 tolerances at the rim, or off by a mix of offset, radius and tilt. A drum that stands on the mouth of a hole of its radius and is tilted within the tolerance can be `SingularIntersection`, for the two walls cross as whole surfaces, or `UnsupportedPair` at about 0.98 tolerances at the rim. A ring that stands on a ring with the same bore, tilted within the tolerance at the bore, can be `Unsolved`, `SingularIntersection` or `UnsupportedPair`; rings that share no rim fail the same way at the same tilts, so joining the rims does not cause it. These were `EdgeOnFace` before drums were joined, and none of them gives a body.
- Round walls that overlap by a lens under about 32 tolerances wide can be `Unsolved`: no point of a piece is 16 tolerances from its edges (see "Groups of faces"). Drums of radius 2 and 2.5 that overlap by 28 tolerances are refused, and by 40 are answered.
- A round rim that only touches a straight edge of the face it lies on, such as that of a drum of radius 2 standing at (6, 4) on a cube of side 8, is `TangentContact`.
- Nearly flush faces that are tilted by about the tolerance are often `TangentContact` from the step that finds the vertices.
- Faces whose planes are off by exactly the tolerance are not taken as one plane, and the call can still be refused, as `EdgeOnFace`, `TangentContact`, `GuardBandViolation`, `AmbiguousVertices`, `Unsolved` or, for a union, `NonManifoldResult`; stacked drums of one radius are among these cases. Where a call on two drums of one radius that are sunk into one another by exactly the tolerance is answered, the caps are taken as flush: the intersection is empty and a subtraction leaves the first drum whole.
- Two flush planes that meet at an edge, or three at a corner, can each be under the tolerance off while the two bodies' edges or corners there are the tolerance or more apart: off by 0.9 tolerances each, two edges are 1.27 apart. They are then not one, and the call can be refused: as `Unsolved` where one box stops short of the other on both planes and no corners are near, the step that splits the faces finding two ends apart, and else as `AmbiguousVertices` or `GuardBandViolation`. The box that stops short, less the other, is still answered as empty.
- Three plates whose flush faces step by half a tolerance or more can be `AmbiguousVertices` or `GuardBandViolation`, depending on which two are joined first. Stepping by 0.4 tolerances they give one body.
- An overlap that only a stored tolerance makes is `EdgeOnFace`.
- Flush faces within the tolerance of one another are a gap apart, and far from the origin `Body::volume` counts such a gap times the distance: see "Volume far from the origin loses accuracy". A sweep placed up to about 1 km out saw 57.8 mm3 for a box of 64 mm3, which measured 64 once moved back.

**When it matters.** The first, for a caller that wants one face for one plane. The second, for one that saves IDs and swaps operands. The third, for round parts stacked with axes that are badly known. The fourth, for round parts that overlap only by a thin lens. The fifth, for round parts set against an edge. The others, for imported parts with small gaps and tilts.

**Options.**
1. **Leave the IDs, the tilts and the slivers** until a caller meets them. Recommended.
2. Give the topology crate an operation that hands an ID over, so that the order of the operands does not change IDs.

**Source.** P5-38, flush bodies.

## Stacked drums: a long tilted one can be refused

**What.** Two drums of one radius on one rim, one tilted a little, are `TangentContact` once a seam of one, over its own length, runs the tolerance or more into the other's cylinder carried past its cap, although the two rims are still one circle. With a drum of radius 2 from 0 to 20 tilted on the rim of one from -3 to 0, at a tolerance of 2^-10, a seam on the side away from the lean is refused from a tilt of the tolerance over 20, about 4.9e-5 radians. With the seam on the side of the lean the union was answered up to 2e-4 radians, the largest tried.

**When it matters.** Long shafts put together end to end whose axes are tilted by a few hundred-thousandths of a radian: whether the call is answered then depends on where their seams are.

**Options.**
1. **Let the step that finds the vertices pass an edge that only starts on the end of a wall and has a contact there.** Recommended, with the tangent contacts of P5-41.
2. Leave it, as the call is refused and not answered wrongly.

**Source.** P5-39, stacked rings and near misses.

## Walls on one cylinder: what is still refused

**What.** A boolean answers a plug in a hole, a collar on a shaft, drums that overlap and the like (P5-39). Still refused, with the operands handed back:
- A wall that passes through the round outline that an earlier union left on flat faces, with no wall left beside it: `EdgeOnFace`. A plug flush with the faces of its plate cannot be drilled out again with a longer tool. P5-53, which joins the faces of one plane, would take the outline away.
- Some pairs at about the tolerance end in an internal failure, told as `Unsolved`, with no body. Radii that differ by exactly the tolerance can (`MidpointOnBoundary` of the step that finds the new arcs), as before walls were answered. So can pairs that were refused as `EdgeOnFace` before drums that overlap were answered: axes exactly the tolerance apart; in some placements a cap sunk by exactly the tolerance, or a top exactly the tolerance short of flush, with radii that differ by 0.95 of it; and a drum on an equal one that leans by one to five tolerances. Equal drums with caps sunk into one another by exactly the tolerance can in some oblique placements (the choice of faces and the new arcs); the calls that were answered at that depth had the volume and area of flush drums to within a shift of the tolerance.
- A slanted or wavy edge where the walls are shared, such as the end of a drum cut at a lean, or a hole drilled across a wall, inside the shared part: `EdgeOnFace`. Outside the shared part such edges are answered.
- A flat side that runs into the shared cylinder along a line, as of a slot with a drum of the radius of its round end in it: `TangentContact` (P5-41).
- Walls that are less than the tolerance apart over the angles that both have but not over the whole turn, which is how it is measured: `EdgeOnFace`.
- A short shared height with one body leaning. Plugs and collars of radius 2 that share up to 1.3 of a wall and lean by up to 1.4 tolerances over a height of 0.02 to 0.3 are often refused: as `GuardBandViolation`, `TangentContact`, `EdgeOnFace`, `ToleranceExceeded`, and rarely `Unsolved` (`NoInsidePoint` of the step that places groups, or `NoCorner` of the step that splits faces). In 2500 random pairs (15000 calls) about one call in seven was answered, and no answer had a wrong volume.
- Radii or axes that differ by the tolerance or more: the walls are two. The bodies are judged as separate walls, which the guard band can refuse, and stacked drums with axes 1.5 tolerances apart can be `EdgeOnFace`.
- Parallel drums that overlap with their axes close, so that their walls cross at a shallow angle, often end in an internal failure, told as `Unsolved`, with no body: `EndWithoutVertex` or `MidpointOnBoundary` of the step that finds the new arcs, or `OnOther` of the step that chooses faces. This is no matter of walls that are one, and was so before walls were answered. It has no sharp end in tolerances of offset. With drums of heights 0 to 3 and 1 to 5, random seams and directions, a tolerance of 2^-10 and radii of 0.5 to 15: four calls in five or more failed just over one tolerance, half or more at two, up to about one in ten at 20. The last failures seen were at 5 tolerances for radius 0.5, 40 for radius 2, 120 for radius 10 and 200 for radius 15; none at 500. Radius 100 still failed at 200 and not at 500. At a tolerance of 1e-5 some failed at 400 tolerances and none of those tried at 1000 or more. With the caps of the two flush or end to end such drums are often `EdgeOnFace`, with radius 15 still at 200 tolerances and not at 400. Drums flush at one end or of equal height can also be `Unsolved` (`OnOther`): with radius 15 and axes 5 tolerances apart, 316 of 2400 calls failed so with heights 0 to 3 and 0 to 5, and 381 of 2400 with both 0 to 3; none did with the drums end to end. Radii that differ on one axis showed no such failure, except for thin drums: in a drum of radius 512 tolerances, drums of radius up to at least 20 tolerances (4, 8, 12 and 20 tried) were `Unsolved` (`NoInsidePoint` of the step that places groups), and one of 50 tolerances was answered.
- A seam that runs less than 100 tolerances from a straight side of a part-turn wall, or from one to 100 tolerances from the other seam, also where the walls are exactly one: `GuardBandViolation`, as two new points then fall within the guard band of each other. A side that ends short of both rims of a drum, with the drum's seam outside the part, is answered, and the drum less the part keeps a strip of wall that narrow between them. Seen with radii 1 and 2 at a tolerance of 2^-10.
- Long drums on one rim, one tilted a little: `TangentContact` (see "Stacked drums: a long tilted one can be refused").

**When it matters.** Pins and bushes of imported parts, whose axes are rarely exact, most of all where they share little of a wall.

**Options.**
1. **Take the slanted and wavy edges as a task of their own,** with fitted p-curves on walls. Recommended. The leaning walls go with the touches of P5-41.
2. Compare the walls only over the angles that both have, which takes walls that are less than the tolerance apart there but not over the whole turn.

For parallel drums that overlap with their axes close, which are no matter of walls that are one:
1. **Take them as a task of their own,** that finds why these steps fail where two walls cross at a shallow angle and answers the pairs. Recommended.
2. Refuse them with a fault that names the cause, in place of an internal failure.

**Cost.** Nothing is wrong in a result.

**Source.** P5-39, a plug in a hole.

## A box and a drum: near misses

**What.** One limit of `run` for a box and a cylinder, which the tests of P5-33 pin (`crates/kernel/src/assemble/tests/box_drum.rs`).
- A wall of the drum that passes a side face of the box at the tolerance or more is told apart from it, also inside the guard band, and the result is right. This is the limit that "only vertices are held to the guard band" has below. Strictly under the tolerance they touch, and the call is answered only where the line is inside both faces (see "Touches along a line: what is still refused"), else it is `TangentContact`.

**When it matters.** Only where the boolean is to refuse every near miss inside the guard band.

**Options**
1. **Leave it,** as the result is right. Recommended.
2. **Hold edges and faces to the guard band too,** as "only vertices are held to the guard band" below has it.

**Cost.** None for option 1.

**Source.** P5-33.

## Two cylinders through `run`: what is refused, and slow large ones

**What.** Limits of `run` for two cylinders, which the tests of P5-34 pin (`crates/kernel/src/assemble/tests/cylinders.rs`), for drums of radius 3 and 2 or less at a unit of 1 mm.
- Cylinders of one radius that cross are `SingularIntersection` (P5-42).
- Walls that cross and touch at one point, from inside or outside, give no result: the failure holds the error of `intersect_surfaces`, and no `BooleanFault` (P5-41).
- Parallel walls that touch, or are strictly closer than the tolerance, are answered where the line is inside both walls. The rest of them are refused (P5-41; see "Touches along a line: what is still refused"). Walls on one cylinder that lie on one another are answered (P5-39; see "Walls on one cylinder: what is still refused").
- At exactly the tolerance, the last bit of the sine of a placement or a seam decides between the result and a typed error: `TangentContact`, `GuardBandViolation`, or, for one drum within the other, a failure of `new_arcs` (`EndWithoutVertex`, `MidpointOnBoundary`) or of `choose_groups` (`OnOther`).
- Parallel walls that overlap from outside by the tolerance or a sixty-fourth of it more are `GuardBandViolation`.
- Crossing walls that overlap from outside by about one tolerance (1 to 1.2 of it in the placements tried, and not at 1.5) give no result: `OnOther` of `choose_groups`, or `SingularIntersection` (P5-41).
- Placed at random, two drums are also often `GuardBandViolation` where two new points, such as where a seam crosses and a point of a rim, fall within 100 tolerances of each other (the guard band of docs/design.md). The review of P5-34 met it most at a unit of 0.125 mm.
- With radii of 3 and 1.5 m, fitted curves take about 6 s for each operation in a debug build (see "Wide cylinders with fitted curves are slow").

**When it matters.** The second, for a caller that tells faults apart. The fourth, for a part drawn with a gap of just the tolerance.

**Options**
1. **Leave them to the tasks named.** Recommended.
2. **Report the second as `TangentContact` now,** which needs the two kinds of singular point told apart in `crates/intersect`.

**Cost.** Option 2 is a change to what `IntersectError` says, a public type.

**Source.** P5-34.

## Touches along a line: what is still refused

**What.** A boolean answers planes and cylinders that touch along a line where the line is inside both faces, or where a straight seam or edge is within the band of it, where the two surfaces are within the tolerance of each other (P5-41). Refused, as `TangentContact`:
- A corner, or an edge that does not run along the line, that comes into the band other than where it crosses the line, or crosses it at under about 20 degrees. An edge of a hole that passes within the band may be answered, where it comes within the tolerance of the other surface and so is a touch of its own.
- A seam or an edge past the band by less than a sixteenth of it, which counts as in it.
- Two seams near one line that are apart but within 100 tolerances of each other, such as drums side by side whose seams are both near the line and do not face each other: the guard band refuses the two vertices, and the call is told as the touch.
- Two faces that cross at the seam or edge that stands for the line: a box whose edge the round end of a drum is centred on, a drum whose axis is up to the width of the band past a side, or any ridge within the band (a later part of P5-41).

Any of these may still be answered: a call that the lines refuse as a touch runs the steps again without them, which takes that much longer, and keeps a body, `NonManifoldResult` or `VoidResult` from that.
- A face of the two with a spline edge, wherever that edge is: how near it comes to the line is not worked out.
- A line that ends on the rim or the edge of both faces at once, drums that touch at one point, and an arc that leaves a point of the line.
- A wall that leans from a plane, or from another wall, by a sine whose square times the radius is a 64th of the tolerance or more. The gap of a plane and a wall is taken to the radius, where a leaning rim reaches `r cos a`, and that of two walls in the cross-section of the wider: both are off by less than that product. Without this a very wide, very short drum, such as one of radius 2000 mm and height 0.1 mm at 1e-5 mm, would be taken as touching where it is further off.
- A seam or an edge a few bands from the line, where a later step of the boolean cannot go on: such a call used to give no vouched-for result or a guard band fault, and is `TangentContact` too. Whatever stops a call that has taken up a touch is told so, but for `NonManifoldResult` and `VoidResult`. To tell whether it has, a call that fails looks for the touches a second time.

A seam or an edge in the band stands for the line only if it is straight and on the other face: a curved edge there is left as before. The vertices are then on it, up to the width of the band from the exact line: 0.2 mm for a radius of 2000 mm at 1e-5 mm. A plug that leans in its hole by a fraction of the tolerance, beside a touch, can fail with `EndWithoutVertex`, `OddVertex` or `MidpointOnBoundary` instead of `TangentContact`. No wrong body was seen.

**When it matters.** For caps flush with a face of the other body, round ends on boxes and slots, and crossings beside a touch.

**Options**
1. **Leave them to the later parts of P5-41.** Recommended.
2. For a leaning wall, take `r cos a` for the reach of its rim in place of the refusal, which changes the band of leaning pairs by a little.

**Cost.** Nothing is wrong: the call hands the operands back.

**Source.** P5-41, parts 2 to 4.

## Random pairs and chains: what `run` refuses, and a near miss that measures wrong

**What.** Limits of `run` and of the measures, met by the random pairs and the chains of P5-35 (`crates/kernel/src/assemble/tests/random.rs` and `chains.rs`, at a tolerance of 2^-10 mm; a seed names the case).
- A corner of one box 0.056 tolerances from a face of another (seed 2650, not in the committed set) gives six bodies that pass every check, but the p-curves at one corner of each are 0.074 tolerances apart. `Body::volume` then ignored that gap, and volumes that should add up were 8.4e-4 mm³ apart, on solids of 73 and 117 mm³. PR #467 has since closed such a gap with a straight segment, and the figure was not measured again (see "The error of a measure does not cover p-curves that are off their edges").
- At a unit of 0.125 mm, where the solids are 0.25 to 0.75 mm, most calls are `GuardBandViolation`: the guard band is 0.098 mm.
- The kinds of `RunError::Failed`, which have no `BooleanFault`:
  - `Choose::Groups::NoInsidePoint`: a piece cut off has a mean width under 32 tolerances (pairs 1225, 3292, 3808), as "Groups of faces" has it.
  - `NewArcs::UnsupportedPair`, with `SingularIntersection`: two walls touch at a point (pairs 1845, 2533), as "Two cylinders through `run`" has it.
  - `NewArcs::EndWithoutVertex`: a wall that is off parallel to the axis of a cylinder by less than the tolerance over its height is met in a straight line, and a vertex on a rim is 1.3 tolerances from the end of that line (pair 85). Chains 600, 648 and 690 are refused in the same way; their cause was not looked into.
  - `NewArcs::MidpointOnBoundary`, `NewArcs::OddVertex` and `SplitFaces::OffPatch`: a corner of one operand is 0.6 to 1.1 tolerances from a surface of the other (chains 177, 244 and 226, pair 5479). The last of these gives bodies with some maths libraries, so no test pins it.
  - `NewArcs::EndWithoutVertex`, on the union of a twelfth of a drum of radius 2 whose axis leans by a 64th, its foot at z 1, and an upright drum of radius 0.5 from z 0.25 to 2.25 whose axis is 1.5 from the first one's, 0.01 rad to either side of a side face: the wall of the upright drum comes to the leaning wall near its foot. Its cause was not looked into (P5-41, part 3).

**When it matters.** The first, for a caller that compares volumes more closely than the tolerance times the area. The others, for a caller that wants to be told what is wrong: each is a refusal that hands both operands back.

**Options**
1. **Leave the refusals to the tasks for touching operands** (P5-41), and the measure to its own fix. Recommended. P5-38 answered flat faces on one plane, and left the refusals above that tests pin as they were.
2. **Hold faces and vertices apart by the guard band,** as vertices are, so that the near misses are `GuardBandViolation`.

**Cost.** Option 2 is a change to `new_vertices`, and it refuses cases that give right bodies today.

**Source.** P5-35.

## Putting a boolean's result together: touching points, cavities, IDs, roles and copies

**What.** `assemble`, the step of a boolean that sews the kept faces of both operands into one body, and `record_history`, which says where each entity of it is from, have six limits.
- A result whose boundary comes to one point twice is `NonManifoldResult`: two bodies that rest on each other at a corner, or two parts of one body that a cut leaves joined at a point. That includes a corner whose edges go past a face, or stop short of it, by less than the tolerance, or than what those edges store if that is more. The vertex itself can be farther off, by what it stores. If only the vertex is within what it stores of the face, and no edge is, the two count as apart, as `new_vertices` has it. Of a face that was split, every piece within reach of the point counts, the sum of its own tolerance and that of its edges. So a result can be refused where a loose corner rests on a dropped piece that near to a kept one.
- Where the operands only touch at a point of an edge and one of them is kept, the edge stays cut in two there. The body is right, but it has a vertex that it does not need, and the two halves have new IDs. The report calls them two pieces of the edge, and the vertex made.
- A cavity comes out of these steps as a shell that is inside out. They do not refuse it; the check before returning gives `VoidResult` for it (see above).
- Operands with IDs from two unrelated sources are mostly refused, with `IdNotFresh`, as `copy_from` has it, where something of both is kept. If only one of them is kept, or nothing, the body is made, and its history is refused if a number is in both operands, if a new entity got one that an operand has, or if splitting gave one to something new of each (`ReportError::SharedOperandId`, `NewEntityReusesId` and `AssembleError::SharedNewId`). The last is what two bodies of one saved model give that are loaded each on its own and are both split. It is refused also where one of the two is not in the result. `check_operands` refuses a number that names a vertex, an edge or a face of both, and lets the rest through. What a refusal names is an ID in its own operand, and there the same number can name something in the other too.
- Two edges or two vertices that are made from the same entities have the same entry in the report: the two lines where a plane goes down into a cylinder, or the two points where an edge goes through one. So have two pieces of one face. The report does not say which is which.
- Each operand is copied once to cut it open and once for each way that its faces are used, turned over or not, also where few of its faces change. For each arc the cut can walk all faces of a shell.

**When it matters.** The second, for a feature that names an edge that another body only rested on. The fourth, for bodies loaded each with a source of its own. The fifth, for a feature tree that has to find one of the two again after the operands move. The sixth, for a small hole in a body of thousands of faces.

**Options**
1. **Leave it.** Recommended: the first is a result that a solid cannot have, the third is refused by the check before returning, and the fourth is an error with a name. The fifth needs the rule for names of the feature tree, which is not written yet.
2. **Join the two halves of such an edge again** before the body is given back, with `join_edges_kill_vertex`. The edge has a new ID even so, unless the cut is not made at all.
3. **Refuse operands from unrelated sources in `check_operands`,** before any work.
4. **Work on one copy,** and take the dropped faces out of it before it is cut, where no vertex has more than two arcs.
5. **Number the parts that have the same sources** in `BooleanRole`: vertices along the edge that goes through the face, and arcs by an order that does not depend on that of the operands.

**Cost.** Option 2 is a few lines in `crates/kernel/src/assemble.rs`, option 3 a new cause in a public enum. Option 4 needs both ways to be tested. Option 5 is a field in a crate-private enum, and a rule for the order of arcs that stays the same when the operands move a little.

**Source.** P5-29 (`crates/kernel/src/assemble.rs` and `assemble/history.rs`).

### The geometric validity check samples

**Limit.** `validate_geometry` compares the surface at each p-curve with the
curve at 17 points per smooth piece, and tests the p-curve against the
surface's domain at the same points. A bump between two points is missed, and
so is a p-curve that leaves the domain and comes back between them. A fault
narrower than a sixteenth of a piece can pass.

**When it matters.** For a spline edge with a local wiggle, or a long edge
whose p-curve strays briefly. Smooth analytic shapes are unaffected in
practice.

**Options**

1. **A proven distance bound** per pair of shapes, from phase 5's surface
   bounds. Recommended: it cannot miss, and replaces the sampler in
   `crates/topology/src/geometric.rs` with the same API.
2. **More samples**, or refine where the distance is largest. Cheap, but still
   only a sample.

**Cost.** Option 1 is a task of its own, after the bounds exist. Option 2 is
a constant (`Body::GEOMETRY_SAMPLES_PER_PIECE`).

**Source.** S3 (part a).

### The loop check scales a gap to first order

**Limit.** `validate_geometry` scales the gap between two consecutive p-curves
by the surface's first derivatives at the end of the first, `|S_u du + S_v dv|`.
That is the length along the tangent plane there, not along the surface. For a
gap much smaller than the surface's radius of curvature the two agree to
second order (on a cylinder of radius `r`, a gap of `δ` in `u` is `r δ`, the
chord `2 r sin(δ / 2)`); for a gap of a sizeable part of a turn it overstates
the distance in space, which errs towards a fault. The speed is taken at one
end only, so a surface whose speed changes fast across the gap is measured at
that end's speed.

**When it matters.** Only near the tolerance on a sharply curved surface, or
where the speed changes over the gap: a NURBS patch with a very uneven
parametrisation.

**Options**

1. **The proven bound of phase 5**, which gives the distance along the surface
   between the two (u, v) points. Recommended, with the sampler's bound above.
2. **The larger of the speeds at the two ends.** Cheap, still first order.

**Source.** S3 (part b).

### A missing marker is found only where the surface has no normal

**Limit.** At a collapsed side (a cone's apex, a sphere's pole) the surface's
speed along it is about zero, so a jump in (u, v) there scales to about zero.
`validate_geometry` finds a jump with no marker by scaling it all along the
p-curves on either side, but only at a corner where `Surface::normal` is
`UndefinedNormal` at the end of one of the two p-curves. A row of a spline that
is collapsed only to within rounding still has a normal, so a missing marker
there passes. So does one where both p-curves stop short of the collapsed side
by less than the tolerance.

**When it matters.** For a spline that an import or a fit collapsed to within
rounding, on a face whose builder forgot the marker.

**Options**

1. **Also look where `Surface::checked_normal` finds no normal.** It needs the
   scale of the face, which the check does not work out today. Recommended, once
   such a body turns up.
2. **Take the gap along the p-curves at every corner.** Simple, but it refuses a
   loose corner that is right: a gap under the tolerance at the corner can be
   over it where the surface is wider.

**Source.** S3 (part b), P4-19.

### Some paths along a collapsed side are only sampled

**Limit.** `validate_geometry` decides all along the path whether a collapsed
side stays at its vertex only for a `Line2` at constant `u` or `v`, on the
surfaces this kernel has, and for any `Line2` on a plane. A slanted `Line2` on a
curved surface, a path that is not a `Line2` and a path on another type of
surface are taken at 17 points per smooth piece of the path. A bump between two
of them is missed.

**When it matters.** For a marker whose path is not along a side of the
surface's domain. A builder never needs one: the ends of the path may miss their
neighbours by less than the tolerance, so a path at constant `u` or `v` will do.

**Options**

1. **Leave it** until an import brings such a path. Recommended.
2. **The proven bound of phase 5** for a surface along a p-curve, as for the
   sampler above.
3. **Refuse such a path.** Simple, but it refuses paths that are right.

**Source.** P4-19 (`crates/topology/src/collapsed.rs`).

### A spline side a hair inside the tolerance is refused

**Limit.** Whether a spline side stays within the vertex's tolerance is shown
from the signs of a Bernstein polynomial's coefficients, on pieces halved at
most four times. A side still in doubt is `CollapsedSideOffVertex`, though it may
be inside: a circle about the vertex is accepted up to a radius of
`1 - 1e-9` of the tolerance, and refused at `1 - 1e-15`. The misfit's `distance`
is then that of a control point, at least the tolerance. The bound covers its own
rounding, but not that of the side's control points when the path is inside the
surface's domain or covers part of the side.

**When it matters.** For a side almost exactly as far from its vertex as the
tolerance, a spline whose control points swing far beyond the side itself, or
one with widely spread weights. With the tolerance 2% above the side's true
reach, review saw 372 of 6000 random whole sides refused with weights from
1e-6 to 1e6, and 10 of 6000 with weights from 0.1 to 10. The refusal is safe.

**Options**

1. **Leave it.** Recommended: a side that is meant to be collapsed is far inside,
   and storing a looser tolerance on the vertex settles the rest.
2. **More halvings.** One constant, `HALVINGS`. Each doubles the work on a side
   that is refused.
3. **Exact arithmetic for the coefficients** where the rounding decides.

**Source.** P4-19 (`crates/topology/src/collapsed.rs`).

### The geometric validity check does not cut pieces at surface breaks

**Limit.** Pieces are cut at the breaks of the curve and of the p-curve, not
of the surface. A p-curve's parameter does not map onto a surface's break
simply, so the points near a crease of a surface with breaks are not placed to
fall on either side of it.

**When it matters.** For a face on a surface with breaks, such as a NURBS
surface with interior knots of reduced continuity, where a p-curve crosses
one.

**Options**

1. **Cut at the parameters where the p-curve crosses a surface break.**
   Recommended, with the proven bound above, which needs them anyway.
2. **Leave as is** and rely on the sample count.

**Source.** S3 (part a).

### The loop check's corner test has no room for rounding

**Limit.** The check that the p-curves of a loop meet at each corner (S3b,
#295) compares their gap with the bare tolerance. The p-curve check next to
it allows a few units of rounding on top of an edge's stored value (#293);
the corner test does not.

**When it matters.** When an imported body has a p-curve that is off by its
stored value at a corner, so the gap lands just over the tolerance through
rounding alone. No such file has been seen; the tests of #293 keep their
corners closed so that only the allowance decides them.

**Options**

1. **Give the corner test the same allowance**, scaled by the largest
   coordinate, as the p-curve check uses. Recommended if a real file trips it.
2. **Leave it exact**, and fix such files on import by storing a larger value.

From PR #293.

## Geometry

### The curvature mismatch is a sampled maximum

**Limit.** `curvature_mismatch` and `tangent_mismatch` look at sample points only.
- A peak between samples is missed.
- A path that crosses a break and comes back within 1/64 of a stretch is not cut there.
- Breaks closer together than 1e-10 times the larger end of the domain are not told apart.

**When it matters.** When a loft (P4-15) must prove G2 (or G1, with `tangent_mismatch`) and not only show it.

**Options**

1. **Sample more.** Recommended. The result never falls from `n` to `2n - 1` samples.
2. **A bound from Bezier pieces.** It works for splines only.

**Source.** PR #134; `tangent_mismatch` has the same limit (PR #173, P4-6).

### A pole or apex is left out of the angle

**Limit.** `tangent_mismatch` leaves a sample with an undefined normal out of
the angle; its gap still counts. So the angle across a pole or an apex itself is
never measured, and if every sample is like that, `angle` is `None`, which is
not a match.

**When it matters.** Two cone halves, or a sphere's meridian from pole to pole,
that must be shown G1 at the apex, as lofts that end in a point (P4-14) will need.

**Options**

1. **A limit normal from one-sided derivatives near the pole.** Recommended. It
   needs a rule for how near, which the normal rule does not give.
2. **Leave it to the caller,** who checks the pole by other means.

**Source.** PR #173 (P4-6).

### Paths that run opposite ways

**Limit.** `tangent_mismatch` measures the gap at equal path parameter, so two
paths along the same line in opposite directions show as a large gap, not as a
reversed path.

**When it matters.** Import repair, and loft joins where edges are stored in
opposite senses.

**Options**

1. **Report it as it is.** Recommended: the caller reverses one path (P4-2) and
   measures again.
2. **Try both senses and keep the smaller gap.** It would hide a wrong topology.

**Source.** PR #173 (P4-6).

### A curvature jump where breaks nearly line up

**Limit.** `curvature_mismatch` can report a jump that is only there over a sliver.
- If two surfaces have the same jump at places slightly apart, the sliver between them is a piece of its own and shows the whole jump. A jump from 1 to 9 placed 1e-9 apart gives 8.
- If a path crosses a break in `u` and one in `v` between about 1e-12 and 1e-10 apart, the short piece between them can be read from a neighbouring patch that the path does not enter.

Both make the result too large, not too small.

**When it matters.** For imported or fitted surfaces whose knots agree only to a tolerance.

**Options**

1. **Leave it,** and look at the parameter that is reported. Recommended until a case turns up.
2. **Ignore pieces shorter than the linear tolerance** in model space. It also hides a real narrow span.

**Source.** PR #134.

### Rounding in a small curvature

**Limit.** The error of a curvature is about 2e-16 times the size of the second partials over the first squared, not 2e-16 times the curvature. Measured on nearly flat bicubic patches, the error in 1/mm is:

| Patch size | At the origin | 1 m away | 1 km away |
|---|---|---|---|
| 0.01 mm | 2e-13 | 5e-8 | 5e-5 |
| 1 mm | 2e-15 | 5e-12 | 5e-9 |
| 100 mm | 2e-17 | 5e-16 | 4e-13 |

It is about the same for a true curvature from 0 to 1e-3. It comes from rounding of the stored control points and the partials, so a better formula would not remove it.

**When it matters.** When a mismatch is compared with a limit below these numbers: tiny faces far from the origin.

**Option.** Choose the limit with the size and position in mind, or move the body near the origin.

**Source.** PR #134.

### The box of an arc many turns from zero

**Limit.** The box of a `Circle` arc, shared with the ellipses, places the
extreme points of the curve by `atan2`, and rounding can misplace one that lies
next to the start of the arc. The curve is flat there, but its other
coordinates are not, so the box can come out too big by about `radius * ulp(start)`.
For a radius of 1 km and a start near `MAX_ANGLE` that is about 1e-6 mm. It is
never too small. With a start of 7 radians or less the error is within 1.6
`f64::EPSILON` of the size.

**When it matters.** For a long arc whose parameter starts many turns out.

**Option.** Place the extreme at or after the start by `u.max(start)` before
evaluating it. Not done, since no caller is hurt.

**Source.** The checker's review of G3.

### Derivatives of an `Ellipse2` at the edge of the range

**Limit.** `Ellipse2::derivatives` checks that the point is finite, as the other
shapes do, and not that each derivative is. With vectors near `f64::MAX` it can
return `Ok` with an infinite component. The trait's doc promises `Overflow`
for the position only. A fuzz of extreme bit patterns found it in 3526 of
540845 accepted ellipses. `Circle` and `Ellipse` showed none.

**When it matters.** Only for vectors of the order of 1e308, which no surface
in parameter space has.

**Options**

1. **Leave it.** Recommended until a caller has such a vector.
2. **Return `Overflow` when a derivative is not finite,** which widens the
   trait's promise for every shape.

**Source.** The checker's review of G3.

### Extrusions: thin results and the plane's `v`

**Limit.** `construct` refuses a spline that is not itself straight if its control
points, seen along the direction, are all less than the linear tolerance from the
line through the first control point and the one farthest from it. A straight
spline is refused if they are all that close to the first one, so when it is
pushed along itself. A profile flat to a width just above the tolerance is
accepted and gives a thin surface. A line pushed obliquely gives a plane whose `v`
is the perpendicular share of the push, not the distance, so callers use the
returned `ParameterMap`. A cylinder with a direction within the angular tolerance
of its axis is a cylinder, with the sideways error returned as `deviation`.

An extruded body (P4-22) meets the same rule for every curved side, circles and
arcs included. The side is refused if the curve's control points, seen along the
push, are all less than the linear tolerance from the line through the first
control point and the one farthest from it. At a low angle to the profile's plane
that happens to any curve: what counts is its bend times the sine of the angle.
The error is `ExtrudeError::Side` with `DirectionInProfilePlane`, though the
vector is not in the plane and the caps can be many tolerances apart. A disc
of radius 2 mm pushed 1 m sideways needs a height of 0.00125 to 0.0028 mm,
depending on the direction.

A side given as a straight spline is refused in the same way if the push is
almost along it. A 4 by 3 mm rectangle with such a spline as its bottom edge,
pushed 1 m along that edge, needs a height of 0.0025 mm.

A side made from a `Line` has no such limit. A 4 by 3 mm rectangle of lines pushed
1 km along its longer side and 1e-5 mm up is accepted as a valid solid, with two
walls 4e-11 mm apart, since `validate_geometry` does not look for walls that close.

**When it matters.** A thin surface reaches `validate()`, which sees it. Code
that assumes `v` is the distance for a plane is wrong for oblique pushes. A
profile with a curved side cannot be extruded at a very low angle, and one with
an almost straight spline not at a moderate one either. Nor can one with a
straight spline that the push almost follows. A `Line` in the spline's place can.

**Options**

1. **Leave it.** Recommended: the map and `deviation` carry what is needed.
2. **Refuse a thin surface at construction.** Needs the curve's own plane,
   which `Profile` (P4-9, done) finds, with its tenth-of-tolerance limit.

**Cost.** Small for option 2, now that P4-9 has the plane.

**Source.** P4-7 design, 2026-12-13. The refused sides: P4-22, `a_side_that_cannot_be_made`,
`a_straight_side_pushed_along_itself_at_the_linear_tolerance` and
`a_circle_pushed_at_a_low_angle` in `crates/kernel/tests/extrude_boundaries.rs`.

### Cone: bounding box, and the normal near the apex

**Limit.** `Cone::bounding_box` works out its own rim extremes, though G3's
shared `arc_bounding_box` now exists. That routine needs one positive
multiple of `x * cos(u) + y * sin(u)` for the whole curve, and a cone rim can
have radius zero (at the apex) or a small negative radius (up to the linear
tolerance past it). The normal is `UndefinedNormal` where the radius is within
the linear tolerance of the apex, and G6's `check_normal` in shape-checks does
not yet accept that error.

**When it matters.** The two copies of the extreme search must be changed
together if the rule ever changes. A face reaching the apex would be reported
by `check_normal` as a failure.

**Options**

1. **Let `arc_bounding_box` take a signed radius,** and call it once per rim.
   Recommended once G6 needs the same for the sphere. G7's torus did not: its
   radius stays positive, so it uses `arc_bounding_box` as it is (PR #189).
2. **Leave it.** The cone's copy is tested on its own.
3. **For the normal,** G6 makes `check_normal` accept `UndefinedNormal` up to
   the tolerance. Recommended; no trait change.

**Cost.** Small for option 1; G6 owns option 3.

**Torus.** `Torus::bounding_box` (G7) did not need a signed radius: it calls
`arc_bounding_box` once for each of the two rims of its `v` domain, and once for
each meridian at an end of `u` or at a `u` where an axis peaks. The distance from
the axis on an accepted torus is always above the tolerance, so each arc has one
positive multiple, as the routine needs.

**Source.** PR #167, task G5; the torus note, task G7 part 3.

### Revolutions: a control polygon past the axis

**Limit.** `revolve_spline` refuses a spline when any control point is at least
the linear tolerance past the axis (`ProfileCrossesAxis`), though the curve
itself may stay on one side: a control polygon reaches beyond its curve. A
circle or a line is tested exactly, on the arc or at its ends, so an arc clear of the
axis is accepted where its own spline, given to `revolve_spline`, is refused.

`revolve_solid` also refuses a turn of a spline with a control point less than
the linear tolerance from the axis (`<`), on either side of it, with
`RevolveError::Side` and that distance. Only the ones that go on to the axis with an
end of the spline, at a pole, can be that near. So no side comes nearer to the axis
than the tolerance between its ends, but a curve that is clear of the axis is refused
if its control polygon is not.

**When it matters.** A curve that runs close to the axis, within about its own
bulge, such as a fitted arc that nearly touches it.

**Options**

1. **Leave it.** Recommended: the caller can move the curve off the axis or
   pass a circle, and a refusal is safe.
2. **Subdivide by knot insertion until conclusive,** with a depth cap. Needs a
   stopping rule for a curve that grazes the axis.

**Cost.** Small for option 2 in `Profile::check_crossing`, plus the cap's rule.

**Source.** PR #184, task P4-8 part 1. The ring's limit is from P4-25, and the same one
beside a pole from P4-26.

### Revolutions: a profile that runs along the axis

**Limit.** Only the ends of a profile can collapse. A profile that runs along
the axis between its ends, such as a spline with its middle control points on
it, is not reported: the surface is a single line there, and
`ConstructError::ProfileOnAxis` is for a profile wholly on the axis.

**When it matters.** A spline with a stretch on the axis reaches
`validate()`, which sees a face with a degenerate stretch. `validate_geometry` does not
refuse one: it passed a body whose side was a line for the last piece of its spline.
`revolve_solid` refuses such a spline itself, with `RevolveError::Side`, so only a
caller that builds a body from `revolve_spline` can meet this.

**Options**

1. **Leave it to the body check.** Recommended: such a profile is not made by
   any construction in the kernel, and `validate()` finds the result.
2. **Report it by name** with a new error, found from the control points
   within the linear tolerance of the axis between the ends.

**Cost.** Small for option 2: a scan of the radii already found in `Profile::new`.

**Source.** PR #185, task P4-8 part 2. The body that passed was found with P4-26.

### Revolutions: a short line far from the origin is not along the axis

**Limit.** `revolve_line` takes a line as along the axis, or square to it, if its
angle is within the angular tolerance, `1e-11` rad by default. The corners of a
line made with `Line::between` are rounded to about `1e-10` mm at 1 km from the
origin, which alone turns a line of a few millimetres by more than that. Its side
is then a `Cone` and not a `Cylinder` or a `Plane`. `revolve_solid` builds it:
200 random placements of a 2 mm square ring section, with coordinates up to
1 km, all built (measured for release 9).

**When it matters.** For small features far from the origin about an axis that is
not one of the model's, where the kind of surface counts: `boolean` takes planes
and cylinders only.

**Options**

1. **Build near the origin and move the body,** with `Body::transform`, or give
   the line its exact direction with `Line::new`. Recommended: it needs nothing
   new, and both keep the exact surface.
2. **Judge by `deviation` alone,** well inside the linear tolerance, for a line
   whose corners can be no better than their rounding. It changes the kind of
   surface that P4-8 gives, so it needs a decision.

**Cost.** Option 2 is a second condition in `revolve_line`
(`crates/construct/src/revolve.rs`), with its boundary tests.

**Source.** PR #385, task P4-24 part 1. The rule is P4-8's (PR #185).

### Revolutions: a line of a very small angle far from the origin is refused

**Limit.** `revolve_line` takes a cone's angle from the line's direction, while
its ends carry the rounding of their coordinates. At a very small angle the two
can put the apex more than the linear tolerance apart, and the line is refused
with `Geometry(PastApex)`. The spline surface that P4-8 gave did not refuse it.

**When it matters.** For lines nearly along the axis, ending on it, far from the
origin. It takes a small angle and a distance, not a great length. With a random
tilted axis within 100 m of the origin along each coordinate and 40,000 lines
ending on the axis, the refused were 16,312 at 500 mm and 5e-8 rad, and 18,958
at 2.3 m and 1.3e-8 rad.

**Options**

1. **Take the angle from the two radii when an end is the apex,** so that the
   cone goes through both ends. Recommended: it is a small change, and it needs a
   rule for a quotient that falls under the angular tolerance.
2. **Build near the origin and move the body,** with `Body::transform`.

**Cost.** Option 1 is a few lines in `cone`
(`crates/construct/src/revolve.rs`), with its boundary tests.

**Source.** Task P4-27 part 1.

### Revolutions: a plane can miss a line by more than its deviation

**Limit.** For a line square to the axis whose ends are out of the profile's
plane by different amounts, `revolve_line` gives a `Plane` whose `deviation`
counts only the line's rise along the axis. The plane can be off the true
revolution by what an end is out of the profile's plane, under the linear
tolerance.

**When it matters.** For a caller that adds up `deviation` to bound an error.

**Options**

1. **Report the larger of the two,** as a cone does. Recommended: it is a few
   lines in `plane` (`crates/construct/src/revolve.rs`), with a test.
2. **Say in the docs that a plane's `deviation` is along the axis only.**

**Source.** Task P4-27 part 1. The plane is P4-8's (PR #185).

### Revolutions: a very short edge square to the axis is built

**Limit.** `revolve_solid` refuses an edge along the axis that is shorter than the
linear tolerance, because `Cylinder::new` does. One square to the axis is built,
because `revolve_line` widens its `Plane` by the tolerance on each side, so
`Plane::new` never sees how short it is. The body then has corners closer together
than the tolerance, and `validate_geometry` accepts it: a step of 1e-8 mm was
built at the default tolerance of 1e-5 mm.

**When it matters.** Only for lines made with a finer tolerance than the
revolution's, and then for later steps that take such corners for one point.

**Options**

1. **Refuse it as a wall is,** with `RevolveError::Side` and
   `Geometry(ExtentBelowTolerance)`. Recommended, and before a release carries
   `revolve_solid`: refusing more later breaks callers.
2. **Leave it,** and make lines with the tolerance that they are used with.

**Cost.** Option 1 is a check of each line's length in
`crates/kernel/src/revolve.rs`, with its boundary tests.

**Source.** PR #385, task P4-24 part 1.

### No revolved sheet

**Limit.** `revolve_solid` has no counterpart of `extrude_sheet`: the sides of a
revolution without its caps, or a curve that is not closed turned into a sheet.
No task in docs/plan.md asks for one.

**When it matters.** When a caller wants an open surface of revolution as a body.

**Options**

1. **A `revolve_sheet` for a part turn,** the sides without the caps.
   Recommended when a caller asks: `Motion::sheet` in
   `crates/kernel/src/moved_profile.rs` already does it for extrusions, so it is
   a few lines and its tests.
2. **Leave it to the caller,** who can take the caps off with
   `Body::remove_faces`, but then has to mend the report.

**Cost.** Small for a part turn. A full turn of a closed profile has no caps, so
there is nothing to leave out.

**Source.** PR #385, task P4-24 part 1.

### No revolved profile with holes

**Limit.** `revolve_solid` refuses a profile with holes (`RevolveError::Holes`).
`extrude_solid` makes a tunnel of each. PR #385 left the holes of a revolution to
P4-23, whose text in docs/plan.md is about extrusions only, and no other task has
them.

**When it matters.** For a part turn with a channel through it, such as a bend of a
rectangular pipe. That is a hole of lines along the axis and square to it.

**Options**

1. **Part turns, through the layered builder.** Recommended once a
   caller asks. `Motion::with_hole` in `crates/kernel/src/moved_profile.rs`
   already adds a hole to any stack of one layer. What is left is in
   `crates/kernel/src/revolve.rs`: the corners of each hole need their own radii,
   and one near the axis has to be refused.
2. **Full turns as well.** Each hole is then a cavity in the shape of a ring, which
   is a second shell of genus 1. That waits for the same things as "A full turn
   that encloses a cavity" below.

**Cost.** Option 1 breaks no caller: a part turn that was refused is built.

**Source.** P4-23.

### A full turn that encloses a cavity

**Limit.** `revolve_solid` refuses a full turn of a profile that leaves the axis
and comes back to it more than once (`RevolveError::Cavity`). What is between two
of its edges on the axis would be a cavity: a second shell, facing inward. A part
turn of the same profile is built, since the cavity is open at its caps.

**When it matters.** For a hollow part drawn as one profile, such as a closed
bottle.

**Options**

1. **Subtract the inside,** once booleans can leave a cavity. The first ones refuse
   that as well, as `VoidResult`, until P5-48 in docs/drafts/phase-5.md.
   Recommended: it needs nothing new here, and a cavity drawn on its own is easier
   to change.
2. **Build one shell for each stretch off the axis,** all in one body. Each is a
   stack as now, but `build_layered` starts a new body every time, so it needs a
   way to add to one.

**Cost.** Option 2 is a second entry point to `build_layered`
(`crates/kernel/src/layered.rs`), and a check that the shells do not meet.

**Source.** PR #386, task P4-24 part 2.

### A line along the axis with one end on it

**Limit.** An edge is on the axis if both its ends are less than the linear
tolerance from it. A line along the axis with one end just inside that and the
other at it or just outside is refused by `revolve_solid`, as
`RevolveError::Side` on a part turn, or `RevolveError::CapsTooClose` on a small
one. A full turn gives `RevolveError::TouchesAxis`, or `RevolveError::Side` if an
edge on the axis meets the end that is on it.

An edge drawn within rounding of the linear tolerance from the axis can be built
or refused, as rounding decides, about any axis. On a full turn it is then a solid
without a hole or a ring with a very thin one. A refusal is one of the errors above,
`RevolveError::Cavity` on a full turn or, past the axis, `ProfileCrossesAxis`, in
`RevolveError::Side` or in `RevolveError::Construct`. About a tilted axis it can also be
`RevolveError::Invalid` with `PcurvesApart`.

A near edge can also be past the axis and off the plane of the rest of the profile,
each by less than the linear tolerance, and still be at least the tolerance from the
axis: 0.8 of it each way, for example. Then it is neither on the axis nor found to
cross it. No body is made, but the error is `RevolveError::Invalid` with
`WrongLoopWinding`, which does not name the cause. A part turn, such as 1 radian,
gives the same error, so this is from P4-24 and not only for rings. Refusing a corner
that is past the axis and not on it with `ProfileCrossesAxis`, in `Turn::new`, would
name it.

**When it matters.** For a profile whose edge was meant to be on the axis and is
off by just the linear tolerance, `1e-5` mm by default. That is an input error
more often than a shape.

**Options**

1. **Refuse it.** Recommended: the error names the edge, and the caller can put it
   on the axis.
2. **Take the whole edge as on the axis.** Its far end then moves by the linear
   tolerance or more, and so do the edges that meet it, so the body is no longer
   within the tolerance of the profile.

**Cost.** Option 2 is a second limit in `Turn::ends_on_axis`
(`crates/kernel/src/revolve.rs`), and a stored tolerance on the vertices moved.

**Source.** PR #386, task P4-24 part 2. The edge past the axis and off its plane was
found with P4-25.

### The end of a line can be moved to the axis from farther off than the tolerance

**Limit.** `revolve_solid` judges a corner of the profile by where the next edge
starts. If that is on the axis, a line that ends there, square to the axis or along it,
is taken to end on the axis with it, also when its own end is the linear tolerance or
more away, across a gap. A line square to the axis is moved there. A line along the
axis is on it, so it sweeps nothing, and its end becomes the pole beside a spline that
starts there. A profile made with a tolerance of 1e-2 and turned with 1e-5 had such an
end moved by 5e-3, and `validate_geometry` passed the body, since it does not see the
profile. A spline that ends that far off is refused with `RevolveError::TouchesAxis`,
or with `RevolveError::Side` if the edge on the axis is in two pieces, or with
`RevolveError::UnsupportedSide` if neither end of that edge is on the axis any more, as
on a ball whose spline is off at both ends.

A part turn of a spline that ends that far off, with a line that starts on the axis
across the gap, is refused too, but the error does not name the gap. It names a line:
`ProfileOnAxis` for the line along the axis, `ExtentBelowTolerance` or
`InvalidDirection` for a line square to it, `UnsupportedSide`, or
`RevolveError::Invalid`. A turn so small that the corner comes back to where it was is
`CapsTooClose`.

**When it matters.** For a profile that was made with a looser tolerance than it is
turned with. With one tolerance for both, the end moves by less than twice that.

**Options**

1. **Refuse an end that is off by the tolerance and more than rounding.** Recommended.
   It needs a bound on the rounding of the end of a `Line`, which is worked out from
   its start: 3 mm out, the end of a line to a corner one ulp under the tolerance came
   out at the tolerance or over it.
2. **Take the farther of the two ends without a bound,** as for a spline, whose last
   control point is exact. Tried: it refuses lines one ulp under the tolerance that are
   built now, in three tests of the limit in
   `crates/kernel/tests/revolve_boundaries.rs`.
3. **Check in `revolve_solid` that a profile's gaps are within the tolerance it is
   given.** That finds gaps away from the axis too, which are `RevolveError::Invalid`
   now.

**Cost.** Option 1 is a few lines in `Turn::new` (`crates/kernel/src/revolve.rs`) and
the bound. It refuses profiles that are built now.

**Source.** The review of P4-26, part 1. The rule for lines is from PR #386.

### A rim next to a cylinder is slow or loose on a very large radius

**What.** `revolve_solid` fits the p-curve of a spline side next to a cylinder to a
hundredth of the linear tolerance. The bound of `fit_pcurve` comes down with the square of
the distance between its points, so a radius that is very large against the tolerance needs
thousands of them, and the time grows steeply with the knots of the p-curve. The aim is
therefore given up after 600 knots an arc. The fit is then made again within 10 times the
tolerance, and the edge stores the bound if it is the tolerance or more. In a release build,
one run each of full turns with two parabolic domes at 28 radii from 1 to 4.9e5, at the
default tolerance, the slowest took 13 s (at 2.75e5), and from 1.1e5 one of the two stored
up to 10 times the tolerance. The cost follows the radius over the tolerance, so a radius of
5 at a tolerance of 1e-10 stores about 9 times the tolerance too. A spline with more control
points was not timed.

**When it matters.** For bodies of tens of metres and more, turned far round, and for very
fine tolerances.

**Options.** (1, recommended) A bound in `fit` that lets the derivatives of `S(p(t))` and
`C(t)` cancel on this shape, which would need far fewer points. (2) Aim at a share of the
tolerance that grows with the radius. (3) Write the arcs of the circle as separate edges.

**Source.** P4-26a.

### A fit is made again from the start for every knot

**Limit.** `approximate_control_points`, and so `fit_pcurve`, adds one knot at a time and
then solves the whole least-squares system and measures every residual again. The time
grows with the knots times the data points, and most of it goes into the rows that the
new knot does not touch.

**When it matters.** For p-curves that need hundreds of knots or thousands of samples: the
slowest tests of the cylinder branches spend most of their time here.

**Options.** (1, recommended) Keep the rotated triangle up to the first column that the new
knot changes, and rotate only the rows after it, which gives the same bits. (2) Add more
than one knot a pass, which changes the result. Working out each pass's basis functions
once, for the solve and the residuals both, is done, with the same bits.

**Cost.** Option 1 is state in `BandedLeastSquares` and a proof that the kept part is
unchanged.

**Source.** PR #466.

### What is left of the time of the slowest tests

**Limit.** A second pass at the code behind the slowest tests took about an eighth off the
suite's CPU time with the same results bit for bit, short of the quarter aimed at. What the
profiles show next either changes results or is a larger piece of work.

**When it matters.** For the nightly, which runs the suite ten times under one time limit,
as tests are added.

**Options.** (1, recommended) The fit's restart (above): the solve and its basis functions
are about half of the time of the cylinder-branch tests. (2) Keep a face's flattened
boundary from one point to the next in the kernel's point location: flattening is about a
sixteenth of the kernel assembly tests. Same results. (3) A cheaper norm than `hypot` in
`BandedLeastSquares::add_row`, which is about a sixth of the cylinder-branch tests. It
changes results. (4) Another root finder for the nearest point of an ellipse: sines and
cosines are about half of the random curve pair tests. It changes results. The shares are
from samples of builds at `opt-level` 1.

**Source.** PR #471.

### A closed path's frames do not close

**Limit.** The rotation-minimising frames of a closed path come back to the start
turned about the tangent by the holonomy angle, so a sweep of a closed path has a
twist gap at the join.

**When it matters.** Sweeping a profile along a closed path (a ring or a loop of
pipe), when the end section must meet the first.

**Options**

1. **Spread the closing angle linearly over arc length.** Recommended: the
   frames stay close to rotation-minimising and meet at the join.
2. Leave it to the caller, who turns the end section.

**Source.** PR #182, task P4-16 part 2. `sweep_solid` and `sweep_sheet` refuse a
closed path (`SweepError::ClosedPath`, P4-30).

### A sweep's error is measured at samples, not proved between them

**Limit.** `sweep` measures its error at three parameters in every span, and
looks at a fourth, `(3 - sqrt 5) / 2` of it, before it accepts, where twice the
tolerance passes. That finds a path that repeats between the three, such as a
helix of 16 turns. Between the four the loft may stray further, and nothing bounds
it. A Frenet frame or a fixed direction that fails between two of them is not seen
either.

**When it matters.** A path with a feature narrower than a span's quarter, such as
a tight bend, that the three samples step over.

**Options**

1. **More samples per span, or a sample count the caller sets in `SweepLimits`.**
   Recommended; a field and a setter, not breaking.
2. A bound from the derivatives of the placement. It needs a bound on the frames'
   own derivatives, which P4-16 does not give.

**Source.** PR #248, task P4-17 part 1.

### A path of very uneven speed can be refused as stalled

**Limit.** A sweep waits for more sections only over a span that is too coarse to
judge, going by the turn of the path or its frame, the way the path bends and the
check between the samples. A parameter that runs very unevenly earns no wait of
its own, whether or not the path turns. A line of two poles 10 mm apart with
weights 1 and 1000, or a quarter-turn conic of radius 10 with weights 1, 40, 1
(30 for the 40 is swept), is refused as `Stalled` at 10 sections, and the
message, that more sections would not reduce the error, can then be wrong: the
same line with 32 knot spans is swept.

**When it matters.** A rational path with weights some tens to one.

**Options**

1. **Give the path more knots.** Recommended: it costs the library nothing.
2. Count a span as too coarse also while the parameter speed changes a lot over
   it.

**Source.** The follow-up to P4-30 that sweeps long spirals; P4-17 part 1
(PR #248) did the same.

### A tilted profile is not swept

**Limit.** `sweep_solid` and `sweep_sheet` refuse a profile that is not square to
the path at its start (`SweepError::NotSquare`). Only for a square one is the fold
test of `sweep`, the offset toward the centre of curvature against the radius,
the test of whether the body folds.

**When it matters.** A mitred end, or a profile drawn in a model plane at a path
that leaves it at an angle.

**Options**

1. **A fold test for any profile plane,** from the frames' rate of turn `w`: with
   the plane's normal `m` and the tangent `T`, a point `d` off the path folds
   where `d . (w x m) / (T . m)` reaches the path's speed. Recommended; it lifts a
   refusal and breaks nobody. `PathFrames` would have to give `w`.
2. Leave it. The caller projects the profile onto the normal plane.

**Source.** P4-30.

### A swept body that meets itself away from a bend is not found

**Limit.** The fold test is local. A helix whose turns are closer than the profile
is wide, or a path that crosses itself, gives a body whose sides cross, which
`validate_geometry` does not look for. Nor is a profile that only just clears the
centre of curvature told from one that pinches there, unless a corner ends where
it started. The loops of a profile share their sections, so a hole stays inside
the outside at each `v` however thin the wall: a wall can cross only where the
sweep folds or meets itself in one of these ways, or where the sweep tolerance is
so coarse beside the profile that the surfaces flatten it.

**When it matters.** A tightly wound spring.

**Options**

1. **Test the faces against each other once surface intersection is in
   (phase 5).** Recommended: one test serves lofts and sweeps.
2. Leave it to the caller.

**Source.** P4-30.

### A path that turns back is looked for at samples

**Limit.** A swept body refuses a path that stops and turns back between its
breaks by comparing tangents at 256 equal steps of each smooth piece, so a path
that goes out and comes back within one step is missed there, and is left to the
sweep's fold and error checks. A swept surface (P4-17) does not look at all: it
refuses such a path as one that does not reach its tolerance, and with a
tolerance as coarse as the profile it can accept it.

**When it matters.** A path traced or digitised with a stutter in it.

**Options**

1. **Let `PathFrames` find the turns, from the zeros of the derivative of a
   spline.** Recommended: exact for splines, and one test serves surfaces and
   bodies.
2. More steps, at the cost of every sweep.

**Source.** P4-30.

### A sweep along a line or an arc gives spline sides

**Limit.** Every side of a swept body is a `NurbsSurface` fitted to the
tolerance, also where `extrude_solid` or `revolve_solid` would give an exact
`Plane` or `Cylinder`.

**When it matters.** A boolean on such a body takes the general path, and a pipe
with a straight run does not know it has a cylinder.

**Options**

1. **Leave it to the caller,** who extrudes or revolves. Recommended for now.
2. See a straight or circular path with a frame that does not turn, and build it
   exactly. It changes the kind of surface a caller gets, so it is a change in
   behaviour.

**Source.** P4-30.

### A sweep refits every section on every pass

**Limit.** `sweep` adds one section per pass and refits and measures the whole
loft, so a long path that needs many sections costs time quadratic in them. A
helix of radius 10 in one piece takes 1537 sections and 7 s in a release build
for 40 turns at 1e-4 mm, 2562 sections and 20 s for 4 turns at 1e-9 mm, and
12292 sections and 9 minutes for 4 turns at 1e-12 mm. At 40 turns a tolerance
ten times tighter took up to twice the sections, so four times the time. Such
spirals used to be refused at once, as `Stalled`. A tolerance of at most 256
epsilons of the largest coordinate is under the rounding and is still refused
early; one a little above it can take thousands of sections to meet or to give
up on.

A tolerance that can never be met can take seconds to minutes to refuse, growing
with about the square of the path's length. A line with a ripple of 1e-4 mm, 100
rad/mm, its points noisy by 1e-6 mm and swept to 1e-7 mm, is `Stalled` in a
release build after 29 s over 10 mm (3086 sections), 88 s over 20 mm (5166) and
253 s over 30 mm (8629); over 10 mm it used to stop at 14. The figures depend on
the noise: another sample over 10 mm took 2126 sections and 14 s.

**When it matters.** A helix of many turns at a tight tolerance.
`SweepLimits::with_max_added_sections` bounds the time.

**Options**

1. **Split every span whose error is over the tolerance in one pass.** Recommended;
   the budget then counts in batches.
2. Fit each smooth piece on its own and keep the pieces of a sharp path.

**Source.** PR #248, task P4-17 part 1.

### A path whose parameter speed jumps converges slowly

**Limit.** The sections' `v` is the path parameter. Where the speed of the
parameter changes at a break, the loft interpolates a placement that is not smooth
in `v` across the break, so the error falls slowly there.

**When it matters.** A path of two splines with very different parameter speeds.

**Options**

1. **Reparameterise the path by arc length before the sweep.** Recommended; the
   caller can do it today.
2. One loft per smooth piece, joined by a sharp section.

**Source.** PR #248, task P4-17 part 1.

### Rounding-level kinks need a larger crease angle

**Limit.** `PathFrames::new` refuses a break whose tangents meet at
`tol.angular()` or more. A path from stored control points can have kinks near
rounding size (see P4-5), and there is no parameter to allow a larger angle.

**When it matters.** Paths read from files or made by joins far from the origin.

**Options**

1. **A crease angle in `PathFrames::new`, defaulting to `tol.angular()`.**
   Recommended; this changes the signature, so it needs the owner's word.
2. The caller fixes the path first.

**Source.** PR #182, task P4-16 part 2.

### The step estimate looks at two points of each step

**Limit.** The rotation-minimising sampling judges a step by comparing one
double-reflection step with two, through the step's midpoint and through a point
0.382 of the way along it. Twist that lies entirely away from both points, or
that comes back to the same tangent and chord at both, is not seen, and the step
is accepted. A helix whose steps hold whole turns is caught by the second point;
a path built to defeat both points is not.

**When it matters.** A path whose twist is concentrated in short stretches much
narrower than a quarter of a smooth piece, such as an analytic path with a sharp
local feature. A NURBS piece of low degree cannot turn far enough between the
points to hide it.

**Options**

1. **Bound the tangent's turning over a step from the curve's control points (the
   hodograph's), and halve while it is above a fixed angle.** Recommended for
   NURBS paths: the bound is complete. Analytic paths would need their own.
2. More probes per step: cheaper, but still a finite set that a path can defeat.

**Source.** PR #182, task P4-16 part 2.

### Rounding in a point turns a path's frame a little

**Limit.** `PathFrames` uses a step's chord and second mirror while the chord, and
the product of the two, are longer than the linear tolerance. An end that is off
by a distance turns the frame by up to four times that distance over the product.
Rounding in a point grows with the size of the coordinates, to about 1e-10 mm at
1 km, so a step at the limit is good to some 4e-5 rad there. Just past a sample
that does not matter, as the tangents are all but the same. Where a path passes a
sample's point at an angle, 9e-8 rad was measured at 10 m. With a tolerance under
the rounding a step can turn the frame by any angle.

A shorter chord is still used where it lies along the sum of the two tangents, if
these are at most 0.1 apart or it is longer than 1000 times the rounding of the
largest coordinate (2.2e-7 mm at 1 km). That leaves two errors, on plane paths too:

- After a bend tighter than the tolerance, or a cusp, the frames carry the rounding
  of such chords. Of 400 random plane bends and 400 plane cusps at each place, the
  worst was off by 3e-10 rad at the origin, 9e-6 at 100 mm, 5e-4 at 10 m and
  1.2e-3 at 1 km.
- Between knots a few ulps apart a spline can go round a corner in less than the
  rounding of its points. Each step there between tangents at most 0.1 apart can
  then turn the frame by up to 0.01 rad, and every later frame with it. Of some
  7400 random plane splines of degree 2 and as many of degree 3 at each place, the
  worst was 1.5e-2 rad off, not counting any that turns straight back (the entry
  below). Corners of 45 to 120 degrees between legs of the same length are taken in
  larger steps, and were right to 1e-4 rad. Before, all of these were up to 3 rad
  off.

**When it matters.** Where a path passes a sample's point the error is far below
what a sweep's fit asks. A tolerance under the rounding is not within the dynamic
range of docs/design.md, where rounding stays far under the tolerance. The bends
take a feature under 1e-5 mm, where any real profile folds. The corners take a
spline whose control points make one at knots that differ only in the last few bits.

**Options**

1. **Leave it.** Recommended until such a spline is met in use.
2. Ask the longer chord of every step, however close the tangents. Tried: the
   corners were then right to 1e-4 rad and the bends up to twice as good. At 1 km
   the frames of 117 of 400 helices moved, by up to 7e-6 rad, and one plane curve
   and one plane spline of 400 each had a frame go from under 1e-6 rad off to over.
3. Compare the product with the rounding of the largest coordinate. It needs a
   bound on the rounding of a curve's own evaluation, which can be far larger than
   the coordinates suggest.

**Source.** PR #424.

### A path's frames do not follow what happens inside the linear tolerance

**Limit.** Where a path loops, bends or turns back within the linear tolerance,
`PathFrames` has no step whose ends fix the turn, and takes the smallest rotation
between the tangents. On a plane path that is right but for the rounding of the
entry above, unless the tangent is reversed from one sample to the next. `x` stays
there, where in the plane it would turn half round; it can end on either side where
the tangent is reversed but for rounding. On any other path, every frame after a
cusp or after a bend tighter than the tolerance is off, by any angle where the bend
is all but a cusp. On the path (10 u^2, s u, 10 u^3) over [-1, 1.1], whose bend at
0 has the radius s^2 / 20, the frames after it are off as follows, the same from
the origin to 1 km from it. Before, all of these took the plain double reflection.

| s | Radius in mm | Off by, in rad | Before |
|---|---|---|---|
| 1e-2 | 5e-6 | 7.9e-6 | 7.9e-6 |
| 3e-3 | 4.5e-7 | 8.7e-4 | 8.7e-4 |
| 1e-3 | 5e-8 | 1.1e-2 | 3.5e-3 |
| 1e-4 | 5e-10 | 0.11 | 0.038 |
| 1e-5 | 5e-12 | 1.0 | 0.38 |
| 1e-6 | 5e-14 | 2.8 | 2.2 |

Of 2000 random bends of radius 1e-14 to 1e-5 mm, 1002 left the frames off by over
0.1 rad (936 before); 449 were more than three times worse than before, and 239
more than three times better. After a cusp on a sphere the frames of 1600 random
paths, 400 at each place, were off by up to 0.94 rad, the most where the path goes
back almost along itself: 27 were off by over 0.04 rad and 12 by over 0.1 rad.
Before it was 148 and 90, but none at the origin or 100 mm from it, and 109 of the
paths had a frame that was right, to 1e-7 rad (1e-6 from 10 m out), and is now off.
A later run in the review of this change, of random cusps of the same kind from
other seeds, found worse: up to 2.39 rad at the origin and 2.06 rad at 10 m, with
one path at the origin going from 1.2e-3 rad before to 1.36 rad. Of its 4000 cusps
at the origin 45 were off by over 0.04 rad and 16 by over 0.1 rad, where before
none was over 0.04.
The frame where a loop smaller than the tolerance returns can be off by any angle.

**When it matters.** A path with a cusp or a feature under 1e-5 mm. A profile of
any real size folds there, whatever its frames are; but the sections after it are
turned about the path.

**Options**

1. **Leave it.** Recommended: no sweep of a real profile goes round such a bend.
2. Halve the steps inside the tolerance too, while one smallest rotation differs
   from two. The tangents alone say how the frame turns, so this would follow such
   bends. Not tried: it must stop where the rounding of the tangents takes over, or
   it turns the frames after a plane cusp, which are right today.
3. Step across a cusp from samples farther off on both sides, whose chord is
   longer than its rounding. It needs an estimate of its own for the error.
4. Trust every short chord that is far longer than the rounding of the largest
   coordinate, not only one along the tangents. Tried: it is right near the origin,
   but plane cusps from 100 mm out, right today, were then off by up to 1e-2 rad.

**Source.** PR #424.

### A torus touching its axis

**Limit.** `Torus::new` refuses a torus whose smallest distance from the axis
over the `v` domain used is at most the linear tolerance
(`GeometryError::TorusReachesAxis`). Spindle and horn tori, and a lemon or
apple cut that reaches the axis, cannot be built as a `Torus`. Nor can an arc
that stays clear of the axis, if its centre is past it: all of it is on the inner
part of its tube.

**When it matters.** For two kinds of revolved arc. Since P4-27, `revolve_circle` and
`revolve_solid` refuse both with this error:

- A gently bulged side, such as a barrel's, whose centre is the linear tolerance or
  more past the axis, however far the arc is from the axis. This is a common shape.
  Given as a spline, from `NurbsCurve::from_circle`, it is built.
- An arc whose centre is not on the axis and which ends on the axis or touches it, such as
  a lemon, an ogive or a pointed nose. Given as a spline, one that only ends on the
  axis is built if its control points stay on the profile's side.

The error's `distance` is that of the whole tube, the ring radius less the tube's, and
not the arc's. For a barrel of radius 5 mm about a centre 1 mm past the axis it says
-4 mm, though the arc is never nearer than 3 mm. A message that names the centre past
the axis would be clearer.

**Options**

1. **A separate shape** for the surface that reaches its axis, so `Torus` keeps
   a total `normal`. Recommended.
2. A spline for those surfaces, which loses the exact torus.
3. Loosen the rule in `Torus::new`: cheap in code, but `normal` becomes
   fallible at the axis. It would store the linear tolerance in `Torus`, as
   `Cone` does, which adds a field and changes `PartialEq`, and the record
   would store it too.

**Cost.** Option 1 is a new type in `crates/geometry` and a new surface kind
through the dispatch, as the sphere and cone were.

**Source.** PR #187; task G7, part 4 (the record); task P4-27, part 2.

### Mirroring and scaling of shapes

**Limit.** `RigidTransform` is a rotation and a translation stored as a
`Frame`, so it cannot mirror or scale a shape. A mirror would turn every
right-handed frame left-handed. plan.md calls both a later task; none exists
yet.

**When it matters.** Mirrored parts (a left hand from a right hand) and unit
changes of a whole model.

**Options**

1. **A separate mirror operation** that flips the handedness of every frame
   and reverses every loop, so that normals keep pointing away from the
   solid. Recommended: it is the reason design.md gives for keeping
   transforms rigid.
2. **A general affine type,** with the tolerance rescaled for a scale. Needs
   every shape to say what a shear does to it, which most cannot.
3. **Convert to NURBS first.** Rejected: loses the exact shapes.

**Cost.** Option 1 is a new type next to `RigidTransform`, not a wider one,
plus a method on `Curve` and `Surface` that every implementor and mock must
gain again.

**Source.** PR #202 (G1-1).

### Positional error of long chains of moves

**Limit.** `RigidTransform::compose` and `inverse` rebuild the axes, so the
rotation stays orthonormal to a few ulps over any number of compositions. The
translation does not get the same treatment: each composition adds rounding
to the origin, so its error grows with the length of the chain.

**When it matters.** Thousands of incremental moves of one body, each
composed with the one before.

**Options**

1. **Compose each move from a fixed reference** (the shape as first placed)
   instead of from the previous result. Recommended; the caller's change
   only.
2. **A compensated sum for the origin** inside `compose`, which keeps the
   error at one rounding instead of one per step.

**Cost.** Option 1 is nothing in the kernel. Option 2 is a few lines in
`crates/geometry/src/rigid.rs`.

**Source.** PR #202 (G1-1).

### Rotation and translation constructors for RigidTransform

**Limit.** `RigidTransform::new` takes a `Frame`, so a caller who wants "turn
30 degrees about this axis" or "move by this vector" builds the frame first.
The plan names no convenience constructor, so G1 adds none.

**When it matters.** G2 (`Body::transform`) and the first callers that move
shapes by an angle or a distance. usage.md spells out a `Frame::new` for a
quarter turn.

**Options**

1. **A translation constructor taking a `Vector3`, and a rotation
   constructor taking a point on the axis, the axis and an angle,** each
   built through `Frame::new`. Recommended: small. The names are for the
   owner to choose.
2. **Leave it to callers.** No cost now; each caller repeats the frame
   construction.

**Cost.** A few lines in `crates/geometry/src/rigid.rs` and their tests; no
change to `moved` or to any implementor.

**Source.** PR #202 (G1-1).

### A signed area's bound does not cover `evaluate`

**Limit.** `SignedArea` bounds the rounding in the arithmetic that makes an
area from its inputs as given. A loop's area will be taken through the
evaluated ends of its pieces, and the bound leaves out the error of
`evaluate` itself, a few ulps in each corner. The sign is certified for the
loop through those corners, not for the true curves.

**When it matters.** A loop whose area is smaller than the corners' own
evaluation error but larger than the arithmetic bound: such a sliver is
judged, and could be wrong for the true curves.

**Options**

1. **Add each corner's evaluation error** to the bound, about
   `sum delta_i * |x_(i+1) - x_(i-1)| / 2`, with an error constant for each
   curve type's `evaluate`. None publishes one yet. Recommended once a
   consumer needs a sign certified for the true curves (S3 or phase 5).
2. **Leave it.** The exact straight rule judges evaluated corners too.

**Cost.** Option 1 is one term where the loop's area is summed (S8a-3), and a
constant per curve type.

**Source.** PR #201 (S8a-1).

### A signed area's polygon sum rounds

**Limit.** `SignedArea::polygon` rounds, with a bound of about
`n u M / 2` for `n` corners and a permanent `M` of the products. A loop
thinner than that is refused, though the exact `orient2d` rule could judge a
straight one of the same shape.

**When it matters.** A mixed loop that really is a sliver, such as a thin cap
or lens. Straight loops keep the exact rule and are not affected.

**Options**

1. **Exact expansions for the polygon part.** `numeric::expansion` is
   private, so making it public is an API decision. Recommended first.
2. **Interval arithmetic for the arcs** as well, if the arcs' bound is what
   refuses.

**Cost.** Option 1 replaces `SignedArea::polygon` in
`crates/geometry/src/signed_area.rs` and opens up the expansion type.

**Source.** PR #201 (S8a-1).

### `closed_form_pcurve` does not say why it has no answer

**Limit.** It returns `None` alike for a pair outside its table, a curve
exactly square to the surface, and a p-curve its constructor refuses. It does
not check that the curve lies on the surface: a curve off it gets the p-curve
of its projection (a ruling's angle and height, a circle's centre and start
direction). On a cylinder the radius and a circle's centre are not read. On a
cone (G4 part 3) the same holds: a circle tilted off the axis gets the p-curve
of the circle about the axis through its centre and start, and a line that is
not a ruling gets that of the ruling through its far end. An exact test for
"about the axis" or "is a ruling" is not possible there. Normalizing some
unit axes again changes their last bits (one of eight skew axes tried,
`(-0.3, 0.8, -0.2)`), so every circle whose frame is built on such a cone's own
z axis would be refused; and a true ruling's direction in a skew frame is
coplanar with the axis only to rounding (exactly in 7 of 200 cases tried).

**When it matters.** A caller that must tell "fit a p-curve instead" from
"this curve is not on this surface" checks the distance itself. On a sphere (G4 part 4a) a circle whose axis is
within the angular tolerance of the sphere's gets the p-curve of the latitude
of its centre's height and its radius, wherever its centre is; on a torus (G4
part 4b) a parallel does the same, and a tube circle's radius is not read.

**Options**

1. **A second function that returns a public error with the reason** (no
   closed form, cannot lie, constructor failure), keeping this one.
   Recommended when a second caller needs the reason. The owner kept G4's
   first part to one public name.
2. **Check the distance inside,** with the linear tolerance. Moves the
   refusals to a different check.

**Cost.** Option 1 is a new function and error type in
`crates/geometry/src/pcurve.rs`; option 2 a distance bound per row.

**Source.** G4 part 1 (PR #252); the cone, G4 part 3.

### A cylinder ruling's angle can be `-π`, and a circle's start `-0`

**Limit.** On a cylinder, `closed_form_pcurve` gives a ruling the angle
`atan2(y, x) + 0.0`, which is `-π`, not `π`, when `y` is a negative zero and
`x` is negative (a line at `(-1, -0.0, -2)` on a cylinder about model z), so
the documented range `(-π, π]` does not hold there. A circle's start is
rounded to the angle grid after the `+ 0.0`, so a start angle of about
`-1e-17` comes out as `-0.0`. The cone rows map `-π` to `π` and add `0.0`
after the rounding; the cylinder rows are left as they are.

**When it matters.** A caller that builds a domain from the start, or
compares the angle with `π`, sees `-π` or `-0.0` on these inputs. Both name the
same point, so nothing is placed wrongly.

**Options**

1. **Apply the cone's two fixes to the cylinder rows**,
   with the existing tests as the check that nothing else moved.
   Recommended.
2. **Leave them,** and say in the doc that the range is `[-π, π]`.

**Cost.** Two lines in `crates/geometry/src/pcurve.rs` and a test each.

**Source.** G4 part 3.

### A closed tube circle in a skew frame spans one turn only to rounding

**Limit.** `closed_form_pcurve` gives a tube circle on a torus a `v` that
starts at `θ0`, the angle of the circle's x axis from the outermost circle, as
`atan2` gives it. It is not put on the 2^-47 rad grid that a circle's start
along `u` is, since the grid would move `π/2` and `π`, the starts at the top
and the innermost circle. So a closed tube circle whose `θ0` is not on the grid
has a p-curve whose ends are one turn apart only to rounding, and may not fit a
`v` domain of exactly one turn. A frame aligned with the torus's (`θ0` of `0`,
`±π/2` or `π`) is exact.

**When it matters.** When G10 or G8 builds a whole torus's `v` domain from a
tube circle's p-curve and the seam's frame is skew.

**Options**

1. **The caller snaps** the domain's end to the start plus one turn, as
   `fit_turn` does for a cylinder. Recommended: it is where the seam is placed
   (G8) already.
2. **Put `θ0` on the grid,** and lose the exact `π/2` and `π` starts.
3. **Put `θ0` on the grid only off the aligned values.** Exact both ways, but
   a rule with special cases.

**Cost.** Option 1 is in the caller; option 2 one call in
`crates/geometry/src/pcurve.rs` and a changed test.

**Source.** G4 part 4b.

### A meridian's p-curve may end past a pole, where the sphere does not evaluate

**Limit.** `closed_form_pcurve` gives a meridian whose domain passes a pole by
up to an arc of the linear tolerance a p-curve whose `v` there is past `π/2`,
by up to `linear / radius`. `Sphere::new` and `Sphere::evaluate` refuse any
latitude past a pole, so the surface cannot be evaluated at that end of the
p-curve, and a face's `v` domain cannot hold it.

**When it matters.** A caller that evaluates the surface at the p-curve's ends,
or builds the face's `v` domain from them,
gets `ParameterOutOfDomain` for such an edge. Only edges that end within the
linear tolerance past a pole reach it.

**Options**

1. **The caller clamps** the end to `±π/2`, where it splits the meridian at the
   pole. Recommended: the split is the caller's already, and the clamp moves
   the point by at most the linear tolerance.
2. **The function clamps** by moving the p-curve's origin so that the end is
   exactly at the pole. The p-curve then no longer matches the curve's
   parameter to rounding, by up to the slack.
3. **Accept no slack** and give `None` one float past `π/2`. A meridian built
   in a skew frame to end at the pole is not exact there, and one that
   rounds past it would then be fitted.

**Cost.** Option 1 is a clamp at the caller; option 2 a few lines in
`crates/geometry/src/pcurve.rs` and its tests.

**Source.** G4 part 4a (the sphere rows); the question was open in the G4 spec.

### The sphere's meridian test of the centre is tight for a small sphere far out

**Limit.** A circle is a meridian only if its centre's offset from the
sphere's, seen from the circle, `atan2(|d|, r)`, is below the angular
tolerance. At the default `1e-11` rad that is `r * 1e-11`: for a sphere of
radius 1 mm about `1e5` mm from the origin, one ulp of a coordinate (about
`1.5e-11` mm) is already past it, so a meridian whose centre was computed
there can be refused by rounding alone.

**When it matters.** The answer is then `None`, and the caller fits the
p-curve instead of using the exact one: safe, but slower and inexact.

**Options**

1. **Leave it** until a caller hits it. Recommended: it errs towards fitting.
2. **Compare the offset with the linear tolerance** instead, `|d| < linear`,
   which does not shrink with the radius; or take the larger of the two.

**Cost.** One comparison in `on_sphere` in `crates/geometry/src/pcurve.rs`
and its boundary test.

**Source.** G4 part 4a (the sphere rows).

### Seam placement moves only line p-curves

**Limit.** `place_loops` places the `Line2` p-curves that the closed forms give. A spline p-curve, such as the fitted one of a curve cut from a cylinder, has no step that moves it by a whole turn, so a face with one cannot be placed.

**When it matters.** When G9 (cutting a cylinder obliquely) and the booleans build faces whose edges are fitted `NurbsCurve2` p-curves on a periodic surface.

**Options**
1. **A translate step for spline p-curves** in `crates/geometry/src/seam/`, beside the `Line2` one: a spline's control points shifted by whole turns of its periodic coordinate. Recommended: the walk and the checks stay as they are.
2. **Take a closure** that moves any p-curve, supplied by the caller. The caller writes the same step each time.

**Cost.** Option 1 is a small enum over the two p-curve types and the end-point readers for a spline, with the tests of the walk run again on splines.

**Source.** task G8, part 1a, PR #321 (`crates/geometry/src/seam/mod.rs`).

### Seam placement: the slack is set by the face's widest rim

**Limit.** On a cone, a sphere or a torus, `place_loops` treats two ends as the same point when their angles differ by less than `linear / rmax`, `rmax` the largest distance from the axis over the face's p-curves and lone points. Near a narrow end of the face (towards a cone's apex, a sphere's pole or a torus's inner equator) that angle is an arc shorter than the linear tolerance, so a gap there that is under the tolerance, measured round the surface, may not be snapped and stays a gap. No end is ever snapped by more than the tolerance.

**When it matters.** A face that is wide at one rim and reaches close to the axis at the other, such as a spherical cap or a cone cut near its apex.

**Options**
1. **Keep the face-wide slack.** Recommended: a snap never moves a point of the face by more than the linear tolerance, and a gap left open is reported by the checks that measure gaps.
2. **A slack per end**, `linear / (distance from the axis there)`. It grows without bound towards the axis, where it would join ends a turn apart.

**Cost.** None until a case is found; option 2 is local to the rows of `place_loops` in `crates/geometry/src/seam/mod.rs`.

**Source.** task G8, part 1a, PR #321.

## Numerics

### Scaled limits in the remaining shape checks

**Limit.** The shared shape checks (`shape-checks` crate) scale their
derivative limits to each shape, but the normal check still uses the fixed
`ROUNDING` (1e-12). Below about 1e-6 mm it falls into its "either answer is
accepted" branch. For a small shape far from the origin, rounding of the
position dominates the derivative limit, so the check is only about 8e-5
relative there, not the 1e-6 this entry first gave. A stress run of bbe02d5
measured it: on a 0.01 mm block about 2291 mm from the origin, the checks did
not catch faults of 1e-6 mm or 1e-5 mm.

The derivative limit can also be too tight, and report a fault on a right
shape. It allows for rounding by the size of the point, not of the terms that
add up to it. On a thin rotated plane that passes near the origin, with its
frame's origin far along it, large terms cancel to a small point. A face of a
rotated 1000 x 10000 x 5.6e-5 mm block with a corner at the origin is reported
2.1e-5 off where 1.6e-7 is allowed. The same plane passes with its frame's
origin at the origin, or 1000 mm away from it.

**When it matters.** For very small features, small features far from the
origin, or thin rotated faces that pass near it, in shape tests.

**Options**

1. **Scale each limit to what it measures.** Recommended: the normal check's
   to the shape, as the derivative check does, and the derivative check's
   rounding to the largest term of the point, not the point alone.
2. **Choose where shapes are tested.** Test offset shapes centred at the
   origin as well, as the wrong-derivative tests already do, and thin planes
   with their frame's origin at the origin.

**Source.** PR #85. Stress tests of 88de55b and bbe02d5.

### An exact extent predicate

**Limit.** Bounding-box and extent comparisons stay in plain `f64`. The audit
in PR #69 found none that decides topology.

**Option.** Add one when a comparison of that kind first appears, built the
same way as `coincident`: a filter, then exact arithmetic.

**Source.** PR #69.

### Exactly coplanar `orient3d` is slow

**Limit.** `orient3d` on exactly coplanar points, which is common for points
on a plane face, takes about 90 times as long as a call the filter decides,
because the filter cannot decide and the exact expansion runs.

**When it matters.** When many predicates run on planar data.

**Option.** A cheaper exact path for the zero case, such as a staged
adaptive evaluation that stops early.

**Source.** Stress test of aa7f2c2.

### Ten times a decimal session tolerance can be a step under the decimal value

**Limit.** The growth limit is the `f64` product `10 * linear`, rounded to
nearest, and a stored value is compared with it as plain `f64`. With a session
tolerance of `1e-6` the limit is `9.999999999999999e-6`, so the literal `1e-5`
is refused by one step; with `1e-5` the limit is exactly the literal `1e-4`.

**When it matters.** A caller that sets an entity to "ten times the session
tolerance" as a decimal literal, for a session that is not `1e-5`.

**Options**

1. **Keep it, and say so in the docs.** Recommended: callers can read the limit
   from `max_entity_linear()` and pass that. It is cheap to change later in
   `Tolerance::max_entity_linear`.
2. **A few steps of slack** in the comparison. A value just over the limit then
   passes, and "exactly at the limit" has no clear meaning.
3. **The exact real comparison `x <= 10 * s`.** The bound is not an `f64`, so
   no caller or test can name the value exactly at it.

**Source.** T2 (part 1).

## Fitting

### A rank check that can miss ill-conditioning

**Limit.** The solver's rank check compares the smallest `|R_ii|` with the
largest. That ratio is never below `1 / cond(A)`, but it can be far above
it: some triangular matrices have a ratio near 1 and a condition number
that grows exponentially with their size. So a system can pass the check
and still be solved inaccurately.

**When it matters.** When a fit passes the check but its coefficients are
wrong, most likely with many columns and data that barely meets the
Schoenberg-Whitney condition. B-spline matrices built from well-spread data
have not shown it.

**Options**

1. **An incremental condition estimate** on `R` (Bischof, 1990), at
   `O(columns * bandwidth)`, checked against the same threshold.
   Recommended: it keeps the band and the row-by-row solver.
2. **Column pivoting**, which makes the diagonal ratio a reliable estimate
   but breaks the band and the row-by-row scheme.
3. **Singular values of `R`**: exact, but dense and `O(columns^3)`.

**Source.** Task 30.

**Evidence (stress test of aa7f2c2).** The check also passes some exactly
rank-deficient systems: about 13 in 160k random cases, with ratios from
1.3e-12 to 8.9e-10, all just above the 1e-12 threshold.

### Interpolating very uneven parameters

**Limit.** Interpolation is an error (`NotInterpolated`) when the control points
grow so far past the data that rounding alone misses a point by more than 1e-12 of
the data's size. Two parameters much closer together than their values do this,
and so does a high degree.

**When it matters.** When real data has nearly repeated points. In 18,000 random
walks with centripetal parameters and degree 2, 3 or 5, none was refused.

**Options**

1. **Fit by least squares** with fewer control points. `approximate_curve` (task 32) chooses them, but it fits to a tolerance and does not interpolate.
2. **Refine the solution** once, with the residual in higher precision.
3. **Use `interpolate_curve_local`** where a jump in curvature at the points is allowed. It solves no system, so it is never refused for this.

**Source.** Task 31.

### The local curve's curvature jumps at each point, and it does not close smoothly

**Limit.** `interpolate_curve_local` has a continuous tangent only. On smooth, evenly spaced points its error falls by about 8 for each doubling of the points, and that of `interpolate_curve` by 16 or more: with 128 steps along a sine it is 5.3e-6 against 4.6e-8. Points that come back to where they started get no special treatment, so the curve has a kink there. A tangent follows a short step beside a long one, so moving a point of a very short step a little can turn the curve a lot.

**When it matters.** Where a surface is made from the curve and its curvature shows, or for a closed loop of uneven points.

**Options**

1. **Leave it,** and use `interpolate_curve` where smoothness counts. Recommended.
2. **A version for closed loops,** which takes the tangent at the join from the points on both sides of it. Cheap, but it is another pair of public functions.
3. **Degree 5 pieces** with a second derivative at each point, for continuous curvature. The quarter would have to be proved again.
4. **Centripetal parameters.** They keep the same quarter without the limit at sharp turns, and a long piece beside a very short step bends far less. But on uneven points of a smooth curve the error then falls by about 4 for each doubling, not 8.

**Source.** PR #389 (`crates/fit/src/local_interpolation.rs`).

### Two points a hair apart bend a curve

**Limit.** A curve through two points that are very close together follows the direction from one to the other, or nearly stops there. With the second point to one side of the first, `interpolate_curve_local` bends by a quarter of the step before it, and `interpolate_curve` with chord-length parameters by more. With centripetal ones it hardly bends, but it nearly stops, at a speed like the square root of the gap. Between steps of 1 and 1.4, with the second point along the way, its slowest speed is 1.92 times that root at a gap of 1e-3 and 1.81 times at 1e-9. With the second point straight to one side it is 1.23 times at 1e-9, and in some directions far less. On half a unit circle in 16 steps, with a second point 1e-5 from the middle one, the local curve is off by up to 3.1e-2 and the centripetal one by up to 4.6e-3. Both are off by less than 4.7e-5 once the two points are merged. Nothing reports it, short of equal points or parameters too close together for the solver.

**When it matters.** For measured or imported points, where the direction between two that close is noise.

**Options**

1. **The caller merges points closer than the model's tolerance** before the fit. Recommended: `fit` does not know that tolerance.
2. **An option that drops near repeats** and returns the indices of the points it kept, since the parameters belong to those.

**Source.** PR #396, case C2 of `crates/fit/tests/corpus_hard_inputs.rs`.

### An end with a derivative but no position

**Limit.** A fit can fix an end's position, or its position and derivatives. It
can't fix a derivative and leave the position free.

**When it matters.** When noisy data has a known direction at an end but no known
end point.

**Option.** Write the second control point in terms of the first, and solve for the
first. It stays banded.

**Source.** Task 31.

### Input the solver and parameters refuse

- **Rows in order.** `BandedLeastSquares` takes rows in order of their first
  column, which is how a B-spline fit with sorted parameters produces them.
  Unsorted rows would have to be sorted by the caller.
- **Repeated points.** A point equal to the one before it is an error for
  every parameterization. An option to drop repeats would need to say which
  of the caller's indices survive.
- **No minimum-norm solution.** A rank-deficient system is an error. A fit
  that wants to carry on (for example, by fixing a free control point)
  would need column pivoting or regularisation.
- **Fit tolerance and model tolerance.** `FitTolerance` is not compared with
  the model's `Tolerance`. A fit tolerance tighter than the model's linear
  tolerance cannot be told apart from coincidence and might be refused once
  fits build edges.
- **Parameters near the smallest `f64`.** Ten parameters one subnormal step apart
  (`i * 5e-324`) are refused with `Overflow`, because a basis value over so short
  a span is not finite. The error is right but does not say that the span is the
  cause.

**Source.** Task 30.

### Approximation adds one knot at a time, at data parameters only

**Limit.** Each pass adds one knot and fits again, so a curve that needs `k` knots is fitted `k` times, and the time grows about with the square of the rows when many knots are needed: 0.39 s, 1.6 s and 6.8 s for 1000, 2000 and 4000 noisy rows at degree 1 with no limit on knots. Every knot is a data parameter, so the knots are not placed where an optimiser would put them. A true corner in the data at degree 2 or more is made by many knots, where one knot repeated `degree` times would be exact; to a tolerance far under the spacing of the data it can be out of reach (degree 2, spacing 1/400: 1.4e-4).

**When it matters.** For thousands of rows with a loose budget, or for data with sharp corners at a high degree.

**Options**

1. **Fit each side of a corner and join them,** with the corner as a fixed end of both and `NurbsCurve::join`. It needs no change here, and the corner is exact. Recommended. The time for thousands of rows stays as it is.
2. **Insert a knot in every span over the tolerance at once.** Fewer passes, at the cost of more knots.
3. **Repeat a knot** at a corner that is found, which needs a rule for finding one. It would also move the fits of p-curves.

**Source.** PR #130, and case C3 of `crates/fit/tests/corpus_hard_inputs.rs`.

### One tolerance for all points

**Limit.** The tolerance is one number for the whole fit. There is none for a single point, or one at each end.

**When it matters.** When some points are known to be more exact than others, such as a data point that a neighbouring edge shares.

**Option.** A weight or tolerance for each point, which the stopping test and the least squares would both have to take.

**Source.** PR #130.

### The bound between points measures the data's polyline

**Limit.** `curve_sag_bound` compares the curve with the straight lines between the data points, not with the shape the data came from. A curve fitted to a coarse sampling of a bulge passes it while the source is far away. The bound is also not tight: about twice the true distance at degree 2, 4/3 at degree 3 and 6/5 at degree 5 on a smooth curve through close data.

**When it matters.** When the data is sampled coarsely compared with the source's curvature. S7 (the p-curve fit) has its own bound on the source's error.

**Options**

1. **Leave it,** and add the source's own distance to its chords where it is known. Recommended.
2. **Make the bound tighter,** by cutting each piece again, at the cost of more work.

**Source.** PR #131.

### An error in one set of a shared fit does not name the set

**Limit.** A fault in the data of one set (a non-finite point, parameters out of order, too many derivatives) is returned without the set's index. Only `DomainMismatch` names one. A set with too few rows for the shared knots stops all the curves with `SchoenbergWhitney`, and the error does not say which set it was.

**When it matters.** For a loft with many sections, where the caller has to find the one at fault.

**Options**

1. **Leave it.** The caller fits each set alone to find it. Recommended.
2. **A wrapper error holding the set's index and the error,** at the cost of a larger error type that is no longer `Copy`.

**Source.** PR #132.

### A fitted surface has free boundaries

**Limit.** `least_squares_surface` fixes no corner, edge or tangent, except a side of the grid that is one point, which it keeps. The surface is otherwise near the grid's boundary and not on it, so two surfaces fitted to grids that share a line of points do not share an edge.

**When it matters.** When a fitted surface has to meet another face, or pass through its corners.

**Options**

1. **Leave it.** Lofts take their boundaries from curves. Recommended until a caller needs more.
2. **Fit the four boundary curves first** with fixed ends, then the inside with them held. Each step splits into the two directions, but the result is not the nearest surface of all that have those corners.
3. **The whole system with constraints,** which needs a sparse solver.

**Source.** PR #138.

### Surface approximation makes two fits for each knot

**Limit.** Each step fits the whole surface twice, with one more knot in `u` and one more in `v`, and keeps one. A diagonal ridge to 1e-3 at degree 3, about 17 interior knots each way, takes 0.25 s for 101 by 101 points and 1.7 s for 201 by 201. The choice looks one knot ahead, so the knots are not the fewest possible, and a feature that runs diagonally takes many knots in both directions. The largest residual can rise with a knot, and a stop reports the last fit. Asking again with the reported `achieved` as the tolerance finds an earlier fit that is as near, if there is one. Of 24,000 random grids that stopped, 46% then took fewer knots, 49.5% gave the same fit and 4.5% stopped again. Those were all met by asking up to three more times, at up to 5.5 times the first `achieved`. Where two choices tie exactly, rounding decides between them.

**When it matters.** For grids of hundreds of points each way that need many knots.

**Options**

1. **Leave it.** Recommended.
2. **Keep one direction's factorisation** while the other is tried, since only one changes.
3. **Add several knots in a step.** Fewer passes, at the cost of more knots.
4. **Report the best fit of all steps** at a stop, not the last. It changes what `achieved` means, and the curve functions would need it too.

**Source.** PR #139, and PR #399 for asking again.

### No bound on a fitted surface between the grid points

**Limit.** `approximate_surface` is within its tolerance at the grid points. Between them nothing is promised. On one smooth surface sampled 21 by 21 the distance to the source stayed under the tolerance, but that is a measurement.

**When it matters.** When the grid is coarse, or the tolerance has to hold everywhere.

**Option.** The control points of each Bezier patch against the bilinear patch of the four grid points around it, as `curve_sag_bound` does with segments.

**Source.** PR #139.

### Parameters from distances can fit badly

**Limit.** Parameters are worked out from the distances between points, and know nothing of the shape. Where the spacing is very uneven the fit can be poor with no warning. Data that is exactly a quadratic surface, with 25 lines spaced geometrically, is missed by 0.065 with centripetal parameters and fitted exactly with its own. A fit on given knots does not report a miss; `approximate_surface` does. It meets 1e-6 at every point of this data, with 10 knots by centripetal parameters and 6 by chord length, but with uniform ones it stops at 1.13e-6. Between the grid lines the surface is off by 1.1e-3 and 6.7e-3 in `z`.

**When it matters.** For data with strongly uneven spacing whose own parameters are not known.

**Options**

1. **Leave it.** A caller who knows the parameters gives them, and one who does not asks for a tolerance. Recommended.
2. **Correct the parameters.** Move each point's parameter to the nearest place on the fit, and fit again (Hoschek, 1988). On a grid a whole line shares one parameter. We tried two versions of our own that move one parameter for each line and hold the ends, on this data without knots, from centripetal parameters. Moving each line to its nearest place and fitting again took 325 rounds to reach 1e-6. Moving the parameters and the control points together, by Gauss-Newton, took 5 steps to reach 1e-12, but the first two steps put parameters out of order.

**Source.** PR #140 and PR #399, case S1 of `crates/fit/tests/corpus_hard_inputs.rs`.

### Two grid lines a hair apart

**Limit.** Two lines of a grid a very small `gap` apart can hardly determine a surface of degree 2 or more. Take lines at 0, 1/2, `1/2 + gap` and 1, at degree 2 with a knot at 1/2. An error in a value on the two near lines is then divided by `4 * gap` in a control point. At the smallest gap that is accepted there, about 3.5e-13, one unit in the last place of a value of 3 comes to 3e-4, and nothing reports it. Closer lines are refused as `RankDeficient`. How far an error goes depends on the other lines: with one more at 1/4 it is multiplied by only about 1.25, however small the gap.

`approximate_surface` holds its tolerance at the points, and does not see what the surface does between them:

- **The two lines disagree.** The surface climbs from one to the other within the gap, and swings out on both sides. On those four lines a `step` between the two puts a control point at about `step / (4 * gap)`, and the surface reaches half of that. A step of 1e-3 at a gap of 1e-6 gives 125, for points between 0 and 1, and no error. Only where the fit's own rounding is over the tolerance does it stop: for 1e-9, at gaps under about 3.5e-11.
- **They agree.** Most fits are good, but not all. We tried 100,000 random grids with evenly spaced lines and 100,000 with lines at random places, at least 0.01 apart. Each had 5 to 10 lines from 0 to 1 with whole-number heights from 0 to 3, a second line of the same height 1e-6 after one of them, and a tolerance of 1e-9. All were met with one line instead of the two. With both and even spacing, 2.7% stopped at degree 2, since no line over the tolerance had a place beside it for another knot. At degree 3 only one grid stopped, but 0.26% got a control point more than 1,000 times as large. Uneven lines do worse at degree 3: 0.23% stopped and 2.7% swung that far. At degree 2 fewer of them stopped, 1.2%. At degree 3 the rank check can also stop the fit at gaps near 1e-7 to 1e-6, far above the 3.5e-13 of the example at degree 2: the six lines in the corpus swing at 3e-7 and stop at 2e-7.
- **Degree 1 in both directions** has neither trouble, if enough knots are allowed. A knot then has a line of its own, and a point with knots at its lines and at the lines beside them is met exactly.

**When it matters.** For grids put together from two pieces that both have the shared line, or from measurements.

**Options**

1. **The caller merges the two lines** before the fit. Recommended: `fit` does not know which gap is still real.
2. **A higher limit,** which refuses more grids that are fitted well today. It does not help where `approximate_surface` stops for want of a place.
3. **Report the size of the error** with the result, from an estimate of the condition number ("A rank check that can miss ill-conditioning"), or the distance between the points ("No bound on a fitted surface between the grid points"). Either would show the swing.
4. **Give a fit that has no place left a knot at the nearest free one,** even if the line there is near enough. In the case that the corpus records, one more knot makes the fit exact. It changes only fits that stop today, and does nothing about the swing.

**Source.** PR #399, the S3 cases of `crates/fit/tests/corpus_hard_inputs.rs`.

### A fitted surface is not smooth at its pole

**Limit.** `least_squares_surface` and `approximate_surface` keep a side of the grid that is one point, but not its tangent plane. Beside the pole the normal differs from one place along the side to the next. On three quarters of a hemisphere, 33 by 17 points at degree 3, it tilts from the axis by up to 1.50 degrees with no knots at all. With three or more knots in longitude that is 1.36 with no knot in latitude, 0.40 with one and 0.035 with three, so it is the knots in latitude that matter. That is for points on the sphere. With noise of up to 1e-3 in each coordinate of every point but the pole, and seven knots in longitude, knots in latitude no longer help. Over 6000 samples the median is 1.7 degrees with none, 1.7 with one and 4.0 with three, and one sample in twenty is over 2.4, 3.5 and 8.4. Beside the tip of a cone the normal turns with the cone, which is right.

**When it matters.** Where the normal beside a pole is used as it is: shading, an offset, or a fillet that runs over the pole.

**Options**

1. **Leave it.** For points without noise, a tighter tolerance makes the tilt smaller. With noise the tolerance should stay well above it. Over 60,000 samples made in the same way, `approximate_surface` gives a median of 0.8 degrees at 5e-3 and 1.8 at 2e-3. At 2e-3 one sample in twenty is over 4.4 and about one in a thousand over 30, and in rare cases the normal beside the pole points into the sphere. Recommended.
2. **Hold the next row of control points in one plane** through the pole. That makes the tangent plane continuous there, and Speleers and Toshniwal (2020), https://arxiv.org/abs/2012.03229, build smooth splines at such a point. The plane is an unknown of the fit, which then no longer splits into the two directions.

**Source.** PR #390.

### A pole spread by more than rounding is not held

**Limit.** A side of a grid is held as one point only if its points differ from the first by at most 16 EPSILON times the largest coordinate of the grid. A pole that was measured, read from a file with few digits, or worked out from numbers ten or more times as large as the grid's own coordinates, as when it was moved far out and back, can be spread by more. The fit is then free there, as it is at any side, and the normal at the pole can point inwards.

**When it matters.** For grids that do not come straight from a formula.

**Options**

1. **The caller sets the points of the side to one point** before the fit. It knows the side is a pole and how good its data is. Recommended.
2. **A helper that does so for every side within the model's linear tolerance,** which would have to live in a crate that knows that tolerance.

**Source.** PR #390.

### A p-curve fit without a map refuses a path across a pole or apex

**Limit.** `fit_pcurve` without a map takes a curve that ends at a pole of a sphere or
at the apex of a cone, with the angle of its tangent there. A curve that passes through,
or very close to, one may not be followed. Through one it is
`GeometryError::AmbiguousNearest`: `u` jumps there, by half a turn at a pole, so no one
p-curve follows it without a collapsed side between the two halves. Measured close to
one: a circle on a sphere of radius 0.5 to 5.5 mm that passes about 1e-5 to 3e-3 mm
from a pole often ends in `FitError::PcurveBoundNotMet` (or `ToleranceNotMet`) at a
tolerance of 1e-6 after 5,000 to 10,000 samples.

**When it matters.** An edge over a pole that is not a meridian, such as a plane
through the pole of a ball that does not hold its axis.

**Options**

1. **Have the caller split the edge at the pole.** Recommended: a face needs the split
   and the marker whatever the fit does.
2. **Return a p-curve for each half**, which is a new result type.

**Cost.** Option 2 changes the public result of `fit_pcurve`.

**Source.** Task S7, closing it.

### A p-curve fit on a spline surface needs the caller's map

**Limit.** `fit_pcurve` without a map is `FitError::NoParameterMap` on a `NurbsSurface`.

**When it matters.** An edge on a spline surface whose `(u, v)` nobody knows, such as a
curve from a file that has no p-curve. An intersection, a loft or a revolution has the
values from how it was made.

**Options**

1. **The caller makes a map from `NurbsSurface::nearest_point`.** Recommended until
   something needs more. It takes the place of a map as it is, and a wrong foot shows in the
   bound.
2. **Do that inside `fit_pcurve`.** The nearest point can jump: over a seam, beside a crease
   and where two feet are as near. So it needs a search that follows the curve, and has to
   say what it does at a jump.

**Cost.** Option 2 is a task of its own.

**Source.** PR #401 (task S7, slice 6).

### The bound on a p-curve's error is of first order beside a break of the surface

**Limit.** On an interval whose `(u, v)` box holds a break of the surface, the
bound adds `h/2` times a bound on `|e'|`, whose terms are added and not
cancelled. Halving the interval only halves that. For an edge 10 mm long,
meeting 1e-5 mm along a break takes about a million samples. The
box is padded for how far the p-curve can stray, so an interval near a break can
count as beside it.

`fit_pcurve` adds at most 65,536 points to the samples of a fit. Along a join it
runs out of them, and its bound is then not within twice the error, as it is
elsewhere: for an exact p-curve along a profile about 5 mm long it is 1.4e-4 mm. To
meet less than that it needs more samples than its default limit.

**When it matters.** An edge that runs along a join of a revolved or lofted
spline surface. One that only crosses a join pays for a few intervals.

**Options**

1. **Use the smoothness that the surface has there.** Recommended when an edge
   needs it. Along a line of constant `u` or `v` at a break the partials along
   the break are the same on both sides, and a p-curve that stays on it needs
   no others.
2. **Bounds from each side in turn**, for a surface that is smooth on both: the
   larger of the two, with the term for the jump added.
3. **Split the p-curve where it crosses**, which needs its roots against the
   break.

**Cost.** Option 1 is a case in `ErrorBound::interval`.

**Source.** PR #382 (task S7, slice 3), and PR #392 (task S7, slice 4).

### A p-curve is checked against the surface's domain only at the samples

**Limit.** `pcurve_error_bound` refuses a p-curve that is outside the surface's
domain at a sample. Between two samples it may leave, and the bound then speaks
of a surface that is not there.

**When it matters.** An edge along the boundary of its surface's domain.

**Options**

1. **Check the control points** of the p-curve against the domain, which holds
   the whole curve since the weights are positive. Recommended, as a fast answer
   for most: a p-curve can stay inside though a control point does not, so only
   a failure needs the samples.
2. **Leave it to the geometric check** of the body, which samples too.

**Cost.** Option 1 is a few lines, and a decision on what to return when neither
answers.

**Source.** Task S7, slice 3.

### A fitted p-curve is held inside its surface's domain only where the check samples it

**Limit.** A p-curve that `fit_pcurve` returns is inside the surface's domain at every
point where the geometric check of a body evaluates it. Between those, it can be outside
where the edge meets the edge of the domain:

- by a few ulps, very close to an end that is on the edge, since the first and the last
  control point are the map's;
- by a part of the error of the fit, where the path only touches the edge;
- by more, if the map is outside there itself.

An edge along the edge of the domain, or that touches it, can also be refused:

- **An end of the map that is outside**, even by one ulp, is `FitError::Geometry`. So is a
  straight p-curve of degree 1 that rounds outside if it may have no knot.
- **A caller's map that works out `(u, v)` from points in space, far from the world
  origin.** Rounding is taken to be up to 64 EPSILON of the size of the `(u, v)` domain, but
  such a map rounds by the distance from the origin. Of 3,000 sides of faces of 1 to 30 mm,
  on planes up to 10 m from it on each axis, some 2,900 are `FitError::Geometry`. With the
  exact values at the two ends it is 56 to 359, by the kind of curve and the degree.
  Without a map, `fit_pcurve` allows for this itself.
- **A path that touches the edge between the points of the check.** The error of the fit
  can put the p-curve outside there, where it is not moved, and the bound cannot be taken.
  If more samples do not mend that, it ends as `FitError::Geometry`, though the map is
  inside everywhere. Option 3 mends it. This is rare: 23 of 40,000 exact maps of splines
  on a plane that is just the box of their path, at a request of 1e-4 of its size, and
  none at 1e-2.
- **A break of the curve very close to an end that is on the edge.** The check takes
  points between the two, where the p-curve hardly moves with its control points. So the
  control points must move far to make up for one ulp, and the bound goes up by that. It
  can be over the tolerance, which is `FitError::PcurveBoundNotMet`.

The last was measured on straight edges of about 1 m along an edge at 500 mm to 1500 mm,
200 for each entry, for a request of 1e-6 mm:

| Break, from the start | Refused, degree 3 | Refused, degree 25 | Largest bound of the others, degree 3 | Degree 25 |
| --- | --- | --- | --- | --- |
| 0.1 mm | none | none | 3.2e-8 mm | 1.3e-7 mm |
| 0.01 mm | none | none | 3.3e-7 mm | 9.2e-7 mm |
| 0.001 mm | 18 | 65 | 9.5e-7 mm | 1e-6 mm |
| 0.0001 mm | 141 | 195 | 9.6e-7 mm | 1.6e-8 mm |

**When it matters.** A caller's map from points in space, for a small face far from the
world origin. A path that touches the edge of a domain. A curve with a sliver of a span at
its end, along the edge of a domain. Also other code that evaluates a p-curve
between the points of the check, and takes one ulp outside for an error.

**Options**

1. **Fit on a surface whose domain goes on a little past the path.** Recommended, and
   up to the caller: the domains of a plane and a cylinder can be made longer. Those
   of a spline surface cannot.
2. **Give the map's exact value along the edge**, where the caller knows that the edge is
   on it. That is for the second of the refusals, on any surface.
3. **Hold the p-curve inside at its farthest points too**, which are where its derivative
   in `u` or in `v` is 0. That is for a path that touches the edge between the points of
   the check.
4. **Keep the result of de Boor's step between the two values it blends.** Nothing would
   then round past the edge along it, for any spline, with a break close to an end or
   not. It changes the last bits of many points, for every caller.

**Cost.** Options 1 and 2 are none here. Option 3 needs the roots of those derivatives in
`checked_at`, `crates/fit/src/pcurve_fit.rs`.

**Source.** PR #393 (task S7, slice 5), and PR #401 (task S7, slice 6).

### The maths library can decide which knots a fit gets

**Limit.** The solver of the least-squares fits uses `f64::hypot`, and maths libraries
differ in its last bit: on CI, Linux and Windows use two formulas for it. With few
samples for each knot, the errors at two samples can be equal but for rounding, and the
larger one decides where the next knot goes. So on another platform a fit can get other
knots, or need other samples. If the map of `fit_pcurve` goes past the edge of the
domain, one platform can return a p-curve that is inside at every point of the check, and
another an error. Both are right.

This is how often it happened for oblique ellipses on a cylinder of radius 10 mm, at
degrees 2 to 7 and requests of 1e-2 to 1e-4 mm, with three ways to work out `hypot`:

| Map | Ellipses | Other knots or samples | A p-curve or an error |
| --- | --- | --- | --- |
| Inside the domain | 375 | 17 | none |
| Past its edge, by up to 1e-3 mm | 1,126 | 22 | 7 of these |

**When it matters.** A model that is worked out again on another platform, or a test that
compares fits between them.

**Options**

1. **A length of our own in the solver**, from `*`, `+` and `sqrt` only, scaled so that it
   does not overflow. Recommended: a fit to equal points then has equal bits on every
   platform. The sines in a map and in a circle still differ there.
2. **Take errors within a small share of the largest as equal**, and the first of them.
   The knots then seldom depend on a last bit, but the control points still do.

**Cost.** Option 1 is a few lines in `add_row`, `crates/fit/src/solver.rs`, and changes the
last bits of every fit. Option 2 is a few in `largest_first`,
`crates/fit/src/approximation.rs`, and changes the knots of some. Neither changes what
`fit_pcurve` promises.

**Source.** PR #393 (task S7, slice 5).

### A p-curve fit starts again from scratch in each round

**Limit.** `fit_pcurve` fits the map to all the samples again in each round, and
each fit starts with no interior knots and adds them one at a time. The slowest of
6,000 random fits took under a minute in a release build, and 14 took over 10 seconds.
Nearly all of those are flat splines with corners, for tolerances of 1e-8 to 3e-7 of
their size, with 4,000 to 10,000 samples.

**When it matters.** A tight request on a long curve, or on one that is not smooth.

**Options**

1. **Start from the knots of the last round.** Recommended. A knot that a round
   with fewer samples needed is needed again.
2. **Add several knots at a time** in `approximate_curve_2d`, one for each span that
   is over.
3. **Fit only the intervals that changed**, which needs the pieces to be joined.

**Cost.** Option 1 needs a way to give `approximate_curve_2d` its first knots.

**Source.** PR #392 (task S7, slice 4).

### A p-curve fit needs many samples where the edge or its map is not smooth

**Limit.** The p-curve has no repeated knots, so where the curve or the map has a
break, such as a corner or a jump in speed, it can follow it only with knots that are
very close together. For a tight tolerance that ends in an error, in one of two ways:

- **The points of the bound run out**, and the error is
  `FitError::PcurveBoundNotMet`. The bound uses one limit on the fourth derivative
  for the whole domain, and knots that close together make it huge. The bound in the
  error can then be far over the true error.
- **The fit stalls** for want of samples beside the break. `fit_pcurve` then cuts
  every interval in two, not only those beside it. After a few times that is more
  samples than are allowed, and the error is `FitError::ToleranceNotMet`.

This is how far the default limits go for a level circle of radius 10 mm on its
cylinder, written as a spline of two arcs of 1.5 radians, the second one slower:

| Slower by | Tightest request met | Samples | Refused |
|---|---|---|---|
| 1 | 1e-7 mm | 161 | nothing down to 1e-7 mm |
| 1.25 | 1e-6 mm | 190 | 1e-7 mm |
| 2 | 1e-5 mm | 545 | 1e-6 mm |
| 4 | 1e-4 mm | 209 | 1e-5 mm |
| 10 | 1e-4 mm | 191 | 1e-5 mm |

With 100,000 samples allowed, only one of those four refusals was met.

These are the shares of random cubic fits that were met, by the request over the size
of the shape. No edge or map in them was off (the next entry is about those). The arcs
span 0.3 to 1.6 radians each. The speed of each, its angle for a unit of the parameter,
was drawn between 1 and 10, or 1 and 100, evenly in its logarithm. So the speeds of two
neighbours differ by up to that factor.

| Edge | Speeds | 1e-4 to 1e-3 | 1e-5 to 1e-4 | 1e-6 to 1e-5 | 1e-8 to 1e-6 |
|---|---|---|---|---|---|
| 1 to 4 arcs on a cylinder, with corners or jumps in speed | to 10 | 86 of 86 | 92 of 92 | 81 of 92 | 81 of 196 |
| The same | to 100 | 83 of 83 | 83 of 91 | 52 of 90 | 69 of 191 |
| Circle on a revolved spline, uneven arcs | to 10 | 73 of 73 | 72 of 72 | 48 of 49 | 45 of 114 |
| The same | to 100 | 66 of 66 | 52 of 59 | 33 of 64 | 42 of 134 |
| Circle on a revolved spline, 1 to 4 even arcs | the same | 63 of 63 | 48 of 48 | 70 of 70 | 125 of 125 |
| Flat spline of 1 to 4 pieces, with corners | knot spans to 100 | 61 of 61 | 73 of 75 | 61 of 63 | 117 of 127 |
| Ellipse on a cylinder, which is smooth | | 68 of 68 | 46 of 46 | 80 of 80 | 122 of 122 |

A higher degree does worse. Of 1,031 fits of degree 4 to 10 to the shapes with corners,
jumps in speed or uneven arcs, 717 ended in `FitError::ToleranceNotMet`.

**When it matters.** A tight tolerance on an edge with a corner or a jump in speed, or
on a revolved spline with uneven arcs. An edge whose speed is the same on both sides
of each join does far better.

**Options**

1. **Repeat the knot at each break** of the curve, and let the caller name those of
   the map. Recommended: the pieces on both sides are smooth, and a few knots each
   are enough. It mends both.
2. **A limit on the fourth derivative for each span of the p-curve**, not one for the
   whole domain. The points then go where the knots are close together. It mends the
   first, and brings down the bounds of `pcurve_error_bound` too.
3. **Cut only the intervals beside the samples that the fit missed.** It helps with
   the second. `FitError` does not say which those are.

**Cost.** Option 1 needs `approximate_curve_2d` to start from given knots, as the
entry above does, and a setter on `PcurveLimits` for the breaks of the map. Option 2
is in `crates/fit/src/pcurve_bound.rs`, and nothing public changes but the values.

**Source.** PR #392 (task S7, slice 4).

### A tolerance less than twice the distance that an edge is off is hard for a p-curve fit

**Limit.** `fit_pcurve` brings the bound for a p-curve down only to twice the largest
error found. So a p-curve whose error is within the tolerance, but over half of it, is
not always accepted. It gets more samples instead, where the bound is over the tolerance.
An edge that is itself off its surface by over half the tolerance is always in that case,
and so is one whose map is, since no sample brings that distance down.

A smooth one mostly just takes more samples. For the ellipse that a plane at 45 degrees cuts from
a cylinder of radius 10 mm, with tolerances from 1e-3 to 1e-6 mm, that is 34 to 515 where
the edge or the map is off by 0.5 to 0.95 of the tolerance, and up to 1,365 at 0.99. At
0.999 the edge is still met, and the map is refused. Where there are breaks, more of the
fits are refused than of those that are not off. These are shares of random cubic fits:

| Edge or map off by | Ellipses, and circles on even arcs | With corners, jumps in speed or uneven arcs, for tolerances over 1e-6 of the size |
|---|---|---|
| nothing | 622 of 622 | 1,016 of 1,116 |
| up to half the tolerance | 237 of 237 | 335 of 385 |
| 0.5 to 0.9 of it | 167 of 173 | 206 of 328 |
| 0.9 to 1 of it | 40 of 41 | 40 of 89 |

It can also happen to an edge that is not off, if the error of a fit falls between half
the tolerance and all of it: a circle over 5.5 radians on a revolved cone took 2,079
samples at 1e-7 mm.

**When it matters.** An edge from an intersection, which is normally off its surfaces by a
share of its tolerance.

**Options**

1. **Go on cutting intervals for the bound until it meets the tolerance**, where the error
   found does. Recommended: it takes points, not samples. In a trial it met 114 more of
   6,000 random fits and lost none, and took 313 samples for the circle above. The bound of a
   p-curve would then depend on the tolerance asked for, which it does not now.
2. **Ask for more than twice the distance that the edge is off**, where the caller knows
   it.

**Cost.** Option 1 is a few lines beside `cut_until_close`. Nothing public changes but the
values.

**Source.** PR #392 (task S7, slice 4).

### A p-curve fit aims at one distance for both coordinates

**Limit.** `fit_pcurve` fits `(u, v)` to within the tolerance over 4 times a bound
on `|S_u| + |S_v|`, in both. On a cylinder of radius 1000 mm a unit of `u` is
1000 mm and one of `v` is 1 mm, so `v` is fitted about 1000 times closer than it has
to be.

**When it matters.** Where the coordinate in which the surface moves slowly is the
one that is hard to fit, as `v` is for a steep cut through a large cylinder.

**Options**

1. **Fit `(|S_u| u, |S_v| v)`**, with the bounds for the two lengths, and divide the
   control points after. Recommended: fewer knots for the same bound.
2. **Fit in space** instead, with the derivatives of the surface at each sample. It
   is the exact measure, and no longer a plain curve fit.

**Cost.** Option 1 is a few lines in `crates/fit/src/pcurve_fit.rs`. The ends would
have to be kept bit for bit.

**Source.** PR #392 (task S7, slice 4).

### The bound on a p-curve's error could use the slopes at the samples

**Limit.** Between two samples `pcurve_error_bound` adds `h^4/64` times a bound on
the fourth derivative of the error, from the error and its second derivative at
the ends. The first derivatives are worked out too and not used.

**When it matters.** Where many samples are taken only to bring that term down:
a tight request on a long edge.

**Options**

1. **A cubic through the ends and slopes**, with `h^4/384`. Recommended if it is
   measured to matter: the same samples and order of bounds, and about 1.6 times
   fewer intervals. The largest value of a cubic in space has to be bounded.
2. **A quintic**, with `h^6/46080`. It needs bounds of order 6.

**Cost.** Either replaces the formula that plan.md states for S7, `h^2/8` times a
bound on the second derivative.

**Source.** Task S7, slice 3.

### Uneven weights raise the allowance for rounding in a p-curve's bound

**Limit.** Beside a knot, a spline with uneven weights rounds by more, in proportion
to the ratio of the largest weight to the smallest (see "Points at extreme weights,
parameters and coordinates"). `pcurve_error_bound` allows for it, so its bound cannot
be small if the weights are far apart. For a bicubic patch of 100 mm by 100 mm that
is about 4e-10 mm at a ratio of 1e3, and 4e-7 mm at 1e6. The whole domain pays for
it, though only about the last 1/ratio of a span rounds by that much.

**When it matters.** A fit to 1e-5 mm on such a patch, with a ratio over 1e7. A
quarter circle has a ratio of 1.41.

**Options**

1. **Form both shares of de Boor's `f64` step from their own differences**, as its
   wide step does. Recommended if it comes to matter, since it removes the cause
   for every caller, and the ratio can then leave the allowance. As tried, the
   rounding no longer went with the weights: it was under 2e-15 where it had been
   4e-13. It changes the last bits of ordinary points. The two shares can also add
   up to just over 1, which overflows for weights at `f64::MAX`: two tests of
   `nurbs` fail until that is handled.
2. **Take the ratio over the weights that act on a span**, not over all of them.
   It helps where only a part of the spline has uneven weights.

**Cost.** Option 1 is a few lines in `crates/nurbs/src/deboor.rs`, and a look at
every result that is compared to the bit. Option 2 is an allowance for each
interval in `crates/fit/src/pcurve_bound.rs`.

**Source.** Task S7, slice 3.

## NURBS

### A tighter box for NURBS curves and surfaces

**Limit.** `NurbsCurve::bounding_box` is the box of the control points. It
always holds the curve, since weights are positive, but can be much larger
than the curve: a control point pulled far out by a small weight (an arc
near half a turn) stretches it. `NurbsSurface` has the same limit. `NurbsCurve2`
has no box at all, as `Curve2` asks for none.

**When it matters.** When boxes start to prune intersection or proximity
searches, which phase 3 does not yet do.

**Options**

1. **Split at the knots into Bezier pieces** and take the union of their
   control boxes. Recommended. Task 26 has what it needs for
   curves, and PR #128 for surfaces.
2. **Subdivide** each piece until its box is within a tolerance of the curve.
3. **Solve for the extremes** of each coordinate, the roots of a polynomial
   per span: exact, but needs a polynomial root finder.

**Cost.** Option 1 is a few lines over task 26's splitting.

**Source.** PR #88 (task 25).

### Derivative bounds can be low at subnormal coordinates

**Limit.** With control points at coordinates in the subnormal range (about
1e-317), the weighted points are rounded there, and `derivative_bounds` can be
below the true maximum by more than the rounding its documentation allows: by
0.16% on one line of degree 1.

**When it matters.** Not for any model: such coordinates are far below every
tolerance.

**Options**

1. **Say so in the documentation of `derivative_bounds`.** Recommended.
2. **Scale the points up before bounding them.**

**Cost.** Option 1 is a sentence. Option 2 is a pass in
`crates/nurbs/src/bounds.rs`, with tests.

**Source.** PR #380 and #381; found by the release 8 stress test.

### Derivative bounds are loose with uneven weights

**Limit.** `derivative_bounds` gives one bound for the whole curve, dividing by
its smallest weight once for each order. With equal weights that is close to the
largest derivative. With uneven weights it is not, and it gets worse with the
order. The table gives the largest bound over the pieces, divided by the largest
sampled derivative of the whole curve, for orders 1, 2, 3 and 4:

| Curve | Whole curve | Span by span | Quarters of a span |
| --- | --- | --- | --- |
| a circle, in four arcs | 2.0, 3.5, 5.9, 10 | 1.8, 3.3, 5.5, 9.5 | 1.1, 1.9, 2.6, 3.8 |
| random cubics, weights 0.5 to 2, geometric mean | 2.5, 4.7, 9.5, 18 | 1.6, 2.5, 4.2, 6.9 | 1.1, 1.4, 1.9, 2.6 |
| random cubics, weights 0.2 to 5, geometric mean | 4.9, 16, 52, 167 | 2.2, 4.7, 10, 22 | 1.1, 1.5, 2.1, 3.0 |

Each random row is 10,000 cubics of five equal spans, with control points uniform
in a cube and weights uniform between the two limits. A few curves are far worse
than the rest, so the arithmetic mean is much larger: 119 instead of 18 at order
4 for the whole curve and weights 0.5 to 2.

A curve with one tight turn has the same trouble with equal weights: every span
pays for the tightest.

On a surface, `derivative_bounds` does the same for the whole of it, and two
parameters make it looser. The table gives the bound divided by the largest
sampled partial, as a geometric mean over the partials of total order 1, 2, 3
and 4 that are not 0:

| Surface | Whole surface |
| --- | --- |
| an octant of a sphere, one patch | 2.7, 6.2, 16, 44 |
| random bicubics in a cube, equal weights | 1.15, 1.10, 1.07, 1.00 |
| the same, weights 0.5 to 2 | 3.3, 7.2, 17, 40 |
| random bicubics near a grid, equal weights | 1.10, 1.09, 1.07, 1.00 |
| the same, weights 0.5 to 2 | 6.3, 16, 38, 89 |

Each random row is 4,000 bicubics of 3 by 3 equal spans, with weights uniform
between the two limits. In a cube, the control points are uniform in it. Near a
grid, each coordinate of point `(i, j)` is uniform within 0.5 of `(i, j, 0)`. The
arithmetic means are larger: 129 instead of 40 and 287 instead of 89 at order 4.

A mixed partial that is 0 can have a bound that is not: `S_uv` of a cylinder is
0, and on a quarter of one of radius 1 and height 2 its bound is 4.

Weights far apart give `NurbsError::Overflow`, on a surface sooner than on a
curve: entry `[4][4]` grows as the eighth power of their ratio, and if it does
not fit in an `f64` the whole table is refused, also where the entries of total
order 4 or less would fit.

**When it matters.** When a caller chooses a step from a bound, as the p-curve
fit, `fit_pcurve`, does: a loose bound costs samples, never correctness. The
p-curves it fits have equal weights. The surfaces it fits them on may not, such as a
revolved spline. If one span is far shorter than the others as well, `fit_pcurve`
can run out of points: on a patch of 250 mm with uneven weights and a span of 0.16%
of the domain, the bound of an exact p-curve stopped at 0.47 mm.

**Options**

1. **Bounds over a range**, from the control points that act on it. Recommended:
   the caller asks for the interval it is working on. Until then a caller can
   `restrict` the curve to the range and bound that, which is how the last two
   columns of the curve table were measured.
2. **Split inside a span** as well, until halving a piece no longer improves the
   bound. Tighter, and slower.
3. **A method on a surface that takes a total order** and works out no entry
   above it. For the overflow only.

**Cost.** Option 1 is a range of control points, or a part of the net, in
`crates/nurbs/src/bounds.rs`, and a second method on each type. Option 3 is one
more method on `NurbsSurface`.

**Source.** PR #380 (task S7, slice 1), PR #381 (task S7, slice 2), and PR #392
(task S7, slice 4).

### Breaks at removable knots

**Limit.** Every distinct interior knot is listed as a break, even where the
control points make the curve smooth across it (a knot that could be
removed). The shape checks and tangents then treat it as a place where
derivatives may jump, which is safe but splits work needlessly.

**When it matters.** When a fitted or imported curve has many removable knots
and something iterates over its breaks.

**Option.** Knot removal (The NURBS Book, ch. 5) at import or after fitting,
within a tolerance, rather than a smoothness test inside `breaks()`, which
would make the break list depend on a tolerance. P4-3 in plan.md writes knot
removal; nothing calls it after import or fitting yet.

**Source.** PR #88 (task 25).

### Degree elevation loses digits at a high degree

**Limit.** `elevate_degree` splits into Bezier pieces, raises each and takes the
added knots out again with `remove_knot`, so it inherits the removals' rounding.
The change grows with the degree and the number of interior knots, not only
with the degree. Measured in Rust with simple interior knots at random
spacing, size 1: about 1.3e-4 at degree 8 with 10 knots, 1.1e9 at degree 12 with
10 knots; with weights 0.2 to 5, 39 of 40 such curves at degree 12 and every
one at degree 16 to 24 are refused with `ElevationFailed`. The test
`a_curve_whose_added_copies_will_not_all_come_out_is_refused_by_name` keeps one
such curve (degree 12, 10 knots, weights 0.625 to 5), and a seeded search of
40 curves with knots a multiple of 1/16 apart and weights a multiple of 1/8 gave
39 of 40 at degree 12 with 10 knots, and 40 of 40 at degrees 16, 20 and 24 with
10, 6 and 10 knots; degree 13 with 4 knots, 14 with 3, 16 with 2 and 20 or 24
with 1 knot gave none. Two simple knots at
degree 24 with weights 0.2 to 5 lost about 2% of the size in a float
prototype. The returned `DegreeElevation::bound` covered the change in every
measured run, so nothing is silently wrong. Up to degree 5 the change is a few
ulps.

**When it matters.** When P4-10 (compatible sections) raises curves to a common
degree above about 8, or with many interior knots. P4-10 raises sections with
`elevate_degree` and reports the sum of the bounds as `CompatibleCurve::bound`;
it does not use the polar-form route.

**Options**

1. **Elevate as a mean of polar forms by knot insertion.** Recommended if
   P4-10 needs higher degrees. A control point of the degree `p + 1` curve is
   the mean, over the knots in its window, of the control points of the same
   curve on knots with every other interior knot added once more: the polar
   form of the raised curve is the mean of the old one with one argument left
   out (Prautzsch, "Degree elevation of B-spline curves", 1984; Ramshaw,
   "Blossoms are polar forms", 1989; both recalled, not opened). Every step is a
   convex blend of existing points, nothing is extrapolated, and no knot is
   removed. On the same curves it changed the shape by at most 2.4e-15 (11
   ulps of the size) at every degree to 24 and refused none, against the
   losses above. It needs about 130 lines in a new module and the blend of
   `insert.rs` moved into a shared helper, and its 31 tests were checked against
   exact fractions from two unrelated routes. It changes the route the plan
   names, so the plan's P4-4 entry needs the owner's edit. The rejection of
   it for now is in docs/adr/ under the P4-4 pull request.
2. **Do nothing; the caller reads the bound.** Today's behaviour, and enough
   while no caller raises curves above about degree 8.

**Source.** PR #162 (task P4-4).

### Shape-check false positives near piece ends of rational splines

**Limit.** The shared shape checks report a fault on about 10% of random
smooth rational splines, at samples at the very end of a smooth piece. The
curve's derivative matches exact arithmetic to 1e-12 there; the check's
finite-difference error model underestimates the truncation error near piece
ends for rational curves.

**When it matters.** When the checks are run on arbitrary rational splines
rather than chosen ones.

**Option.** Widen the error model near piece ends, or use a one-sided
stencil there.

**Source.** Stress test of aa7f2c2.

### Finite-difference checks of high-order rational derivatives

**Limit.** The shared shape checks confirm NURBS derivatives against finite
differences to order 6 only. From order 8, on short pieces of a rational
cubic, the finite difference is less accurate than the derivative it checks
(1.8e-7 off where 1.6e-7 is allowed, while the derivative is within 1.5e-15
of exact rational arithmetic). Orders up to 16 are checked against closed
forms instead: the rational arc, and polynomial splines.

**When it matters.** If a curve family has no closed form to test against.

**Option.** A higher-order difference stencil in `shape-checks` for orders
above some threshold, or a check against a derivative computed in
double-double arithmetic.

**Source.** PR #88 (task 25).

### Points at extreme weights, parameters and coordinates

**Limit.** `point_at` can be wrong, without an error, in three corners:
- **Beside a knot, with uneven weights.** The place of `u` in its span is
  rounded, as if `u` moved by an ulp or so. With weights in a ratio R that shows
  as an error of up to about R * 3e-16 of the control points' spread for each
  degree, in the last 1/R or so of a span: 3e-13 for a ratio of 1e3, 3e-4 for 1e12.
- **At a subnormal distance from a knot.** The place can round to 0, so with
  weights such as 1e-100 and 1e300 the curve jumps from one control point to
  the next at `u` = 5e-324.
- **Control points about 2^970 times apart,** with weights near the bottom and
  top of the range: the larger point's small share is dropped.

`NurbsSurface` points have the same three corners.

**When it matters.** Not for modelling: the first is an ulp of the parameter,
and the others need coordinates, weights or parameters far outside the model
range.

**Options**

1. **Leave them.** Recommended.
2. **Form both shares of a span from their own differences** on the fast path
   too, which fixes the first for spans that don't start at 0, but changes the
   bits of ordinary results.
3. **Keep the place in the span, and the blend, as wide numbers** on the slow
   path, which fixes the other two there.

**Source.** Stress test of 28f4e6a, and task S7, slice 3, for the size of the first.

### Derivatives where one weight dominates

**Limit.** A derivative is worked out to within rounding of the terms that are
summed for it, not of itself. Where one weight far outweighs the rest, the curve
is almost still and the terms nearly cancel, so a tiny derivative can have few
right digits. If the terms are over about 2^1075, `NurbsCurve`, `NurbsCurve2` and
`NurbsSurface` return `Overflow`, though the exact derivative may be finite. `NurbsSurface`
takes its partials relative to the control point with the largest share, which
removes most of this. Points around 1e-300 apart are a corner of their own: with
uneven weights the ordinary numbers underflow, and a first derivative or partial
can come out as exactly 0.

**When it matters.** For relative accuracy of derivatives that are negligible
beside the curve's size over its span. Weights a modelling operation makes lose
only a few digits.

**Options**

1. **Leave it.** Recommended.
2. **Take the points relative to the point at `u`,** not the first control
   point, which removes most of the cancellation but changes the bits of
   ordinary results.

**Source.** PR #99.

### A normal at a collapsed side or a pole

**Limit.** `NurbsSurface::normal` is `UndefinedNormal` wherever `S_u` or `S_v` is exactly zero, and where the sine of the angle between them is 16 EPSILON or less. A sphere's pole has a normal as a limit, but at a general collapsed side the limit differs with the direction of approach.

**When it matters.** A loft whose end is a point, or a revolved profile that reaches the axis.

**Options**

1. **Leave it,** and let the caller step in from the pole. Recommended.
2. **Take the limit from higher partials** where it is the same from every direction, and refuse the rest.

**Source.** PR #121.

### Normals where a partial has lost its digits

**Limit.** The guard of 16 EPSILON assumes that each first partial is right to a
few units in the last place. Where the terms of one cancel, it has lost more
digits, and `normal` can return a direction that is noise. That happens with one
weight far above the rest, and on a net whose points all lie on one line, where
the exact partials are parallel and the rounded ones are not quite.

**When it matters.** For surfaces that are degenerate, and for weights that an ordinary modelling operation does not make. `checked_normal` with a tolerance is the way to find such a place.

**Options**

1. **Leave it.** Recommended.
2. **Scale the guard by the size of the terms** summed for each partial.

**Source.** PR #121.

### The shape checks reject a right surface whose partial is zero along a line

**Limit.** The finite-difference check in `surface_fault` compares a partial with a difference of lower ones. Where a partial is exactly zero along a whole line, such as `S_uv` along the equator of a sphere patch, the difference holds only rounding, and the check calls a right answer wrong. `NurbsSurface`'s tests use a patch that starts above the equator for this reason.

**When it matters.** For a test of any surface with such a line.

**Options**

1. **Leave it,** and pick test surfaces without one. Recommended.
2. **Scale the rounding bound by the size of the terms** the difference is made from.

**Source.** PR #121.

### Strict order of the angle map at neighbouring values

**Limit.** `AngleMap` increases, but only to rounding. Between two adjacent `f64` values the computed map sometimes steps back: 0.2% of 2.3 million pairs tried. The error against the exact map stays under 1.3 EPSILON of the angle's size (at least 1).

**When it matters.** Only to a caller that relies on strict order between adjacent values, for example a root finder bracketing at the last digit.

**Options**

1. **Leave it.** Recommended.
2. **Clamp each result to its neighbour's,** which costs a second evaluation per call.

**Source.** PR #123.

### A tilted arc refused for its corner

**Limit.** The distance from the plane is tested at the control points. A corner of an arc is up to `sqrt(2)` times as far out as the arc itself, so a tilted arc whose points are all within the tolerance can be refused.

**When it matters.** For an imported circle tilted off its plane by nearly the tolerance. Not for modelling.

**Options**

1. **Leave it,** and let the caller pass a looser `Tolerance`. Recommended.
2. **Measure the curve itself,** a closed form per shape, to accept the exact band.

**Source.** PR #124.

### Surfaces cannot be restricted

**Limit.** A surface takes knots, gives its curves at a constant parameter and
can be split in two at a `u` or `v` (PR #159), but cannot be restricted to a
range or made from unclamped knots. A curve can do both.

**When it matters.** When an operation wants a smaller surface for a trimmed face, or a file has a surface with unclamped knots.

**Option.** The curve operations of task 26, in each direction. Restriction can be two splits; the weights must be scaled over the whole net, as for insertion.

**Source.** PR #128; splitting added by PR #159.

### A surface crease between samples

**Limit.** `find_surface_creases` samples each break line
`CREASE_SAMPLES_PER_SPAN` (8) times per span of the other parameter and
keeps the largest angle. A crease that is sharp only between two samples, a
fold that dies out along its line, is not seen.

**When it matters.** For surfaces whose folds are narrow along the line, such
as a fillet that blends into a crease over a small part of a long span.

**Options**

1. **Leave it,** and raise `CREASE_SAMPLES_PER_SPAN` if a real case is
   missed. Recommended: one constant, and the results stay the same function
   of the surface.
2. **Refine adaptively** between samples whose angles differ, down to a
   stated tolerance. Finds narrow folds, but the answer then depends on the
   stopping rule.
3. **A caller-set sample count.** Changes the signature.

**Cost.** Option 1 is one line; option 2 a day, with its tests.

**Source.** PR #158.

### A crease on part of a line cuts the whole line

**Limit.** `NurbsSurface::split_at_creases` cuts along the whole of each
crease line, even where the crease covers only part of it, so every piece
stays a rectangle in `(u, v)`. Smooth parts of the line are cut too.

**When it matters.** When faces want the fewest pieces, or a fold that dies
out leaves a cut through smooth surface that later operations must sew.

**Options**

1. **Leave it** until faces can be trimmed. Recommended: a rectangle is all a
   `NurbsSurface` can be.
2. **Report the covered range** of each crease, so that a face can cut only
   there with a trimming curve. Changes `SurfaceCrease` and the return of
   `split_at_creases`.

**Cost.** Option 2 is a day, once faces can be trimmed.

**Source.** PR #159.

### A cusp inside one polynomial piece

**Limit.** `find_creases` tests only the breaks a curve lists. A cusp inside
one polynomial piece, where the tangent turns round with no knot there, is
not found.

**When it matters.** For fitted or imported data that has a sharp corner and
no knot at it.

**Options**

1. **Leave it:** put a knot at the cusp, which makes it a break, as usage.md
   says. Recommended.
2. **Sample inside spans** for a vanishing first derivative. Has no natural
   stopping rule.

**Cost.** Option 2 is half a day.

**Source.** PR #154.

### The join of a closed curve

**Limit.** `find_creases` does not examine where a closed curve's end meets
its start, since that is not one of its `breaks()`.

**When it matters.** For a closed profile with a corner at its start.

**Options**

1. **Leave it,** and compare the end tangents with `angle_between`, as
   `with_start` does when it moves the start. Recommended.
2. **A closed-curve option** on `find_creases`. Changes the signature.

**Cost.** Option 2 is an hour.

**Source.** PR #154.

### Rounding read as a crease

**Limit.** The crease rule has no allowance for rounding in stored control
points. At the default angle a smooth join can read as creased: a 0.1 mm
circle 100 m from the origin has join angles near 1e-10.

**When it matters.** For small features far from the origin.

**Options**

1. **Leave it:** the caller passes a larger crease angle. Recommended, as the
   rule stays exact.
2. **An allowance** scaled by the size of the coordinates. The rule then
   depends on where the part is.

**Cost.** Option 2 is a few hours.

**Source.** PR #154.

### Reversing a reversed curve can fail

**Limit.** `reversed()` mirrors each interior knot `k` to `fl(fl(a + b) - k)`.
The sum is rounded in the binade of the larger end, so a knot within an ulp of
the other end can come back on that end, and the second reversal of a curve
that reversed once is refused with `KnotsCollide`. The stress run found it in
about 3 of 10,000 random curves, all with a knot within an ulp or two of an end
and ends in different binades.

**When it matters.** When an operation reverses a curve and later reverses it
back, as a loft or a sweep that flips a section may, on curves with knots
packed against an end.

**Options.** (1, recommended) Mirror from the nearer end: `b - (k - a)` for a
knot in the lower half, `a + (b - k)` in the upper, where the difference with
the near end is exact for close knots, so the round trip is exact there; it
changes the formula recorded for P4-2 and can move other knots by an ulp. (2)
Keep the rule and let a caller that reverses twice keep the original curve
instead of reversing back.

**Source.** PR 161, from the pre-freeze stress run.

Edit (2026-12-13): P4-11 (`line_up_sections`) turns a section at most once per
call, from the input as given, and never reverses a section back, so it does not
meet the second reversal. It can still meet the first: a curve that cannot be
reversed makes the call fail with `Nurbs(KnotsCollide)`, unchanged.

### A match point a rounding past a knot can fail a loft

**Limit.** `split_sections_at` cuts a section at the parameters it is given and joins the last piece of a closed section to its first, moved a turn on. Parameters are further apart there. A match point one rounding past a knot can round to the same place as the knot, and the call fails with `Nurbs(KnotsCollide)`. A circle on [0, 1] with a knot at 0.25, cut at `0.25_f64.next_up()` and 0.8, does so; cut at 0.25, or at 0.25 + 4e-16, it does not. Pieces of different segments are joined by the same function.

**When it matters.** For a caller that works out a match point that is meant to be at a knot, for example from an angle.

**Options**
1. **End the piece at the knot where the move makes the two one**, as `end_past_turn` does for the arcs of a boolean. Recommended. The end of the piece moves by a rounding.
2. **Take a match point near a knot as the knot**, as `line_up_sections` does for a smooth closed section within an eighth of the tolerance. It moves points that the caller gave.
3. **Leave it.** It is a typed error, and the caller can pass the knot.

**Cost.** Option 1 is a few lines in `crates/construct/src/sections/split.rs`, with tests.

**Source.** The oblique cuts that `kernel::boolean` refused for the same reason (`crates/kernel/src/arc_edges.rs`).

### Reversing a curve with many knots drifts its parameters

**Limit.** `reversed()` gives each interior knot `k` the value `fl(fl(a + b) - k)`,
and each such step rounds. Measured against the exact reversed knots, the
parameters of a curve with about 500 knots were off by up to about 1206 ulps
(degree 1, weights 0.2 to 5; the median was about 145), and a curve with 256
knots by about 240. With 64 knots or fewer the error stayed small. The
curve is the same curve to rounding at every parameter; what drifts is where
its knots sit.

**When it matters.** In a long chain of reverses and joins, as a loft or a
sweep over many sections may make, where the drift of each step can add to the
next and knots packed closely can collide (see the entry above).

**Options**

1. **Compute the reversed knots relative to the domain ends, in compensated
   arithmetic.** Recommended. `b - (k - a)` for a knot in the lower half and
   `a + (b - k)` in the upper, with the sum of the pair kept exact by a
   two-sum, so the error no longer grows with the number of knots. It changes
   the formula recorded for P4-2 and can move knots by an ulp.
2. **Accept and document it.** The error is far under the linear tolerance for
   any length of curve in use.

**Source.** This session's measurement of reversed curves of 1 to 500 knots at
degrees 1 to 25 (task P4-2).

### Long chains of knot operations lose digits at a high degree

**Limit.** In a chain of 64 operations that repeats insert, split, join,
reverse and the removal of a knot's `p` copies, the curve drifted by up to
about 3e9 ulps of its size at degree 25, 7.6e4 at degree 16 and 1.8e3 at
degree 12. At degree 8 or less it stayed under about 1.2e3 ulps. The
measurement did not separate the steps, so how much comes from the removals
and how much from the reversals (see "Reversing a curve with many knots drifts
its parameters") is not known. The bound `remove_knot` returned stayed honest: it was above
the true change in every measured run.

**When it matters.** For P4-10, compatible sections, which raises curves to a
common degree: `elevate_degree` takes each added knot out again, so it meets
this at high degree (see "Degree elevation loses digits at a high degree").
The bound still tells a caller the result is poor, but a wide bound is of no
use to a loft.

**Options**

1. **Cap the degree P4-10 elevates to**, and record the cap in the PR's file in `docs/adr/`.
   Recommended while no task needs a higher degree.
2. **Use a better-conditioned removal formulation**, for example one that
   solves for the removed control points from the nearer side of the knot, so
   that the large cancelling terms do not appear.

**Source.** A measurement of chains of knot operations at degrees 1 to 25,
made during the freeze before the release of PRs #158 to #168 (tasks P4-3 and
P4-4).

## Construct

### A profile that crosses itself, or a hole outside the outer loop

**Limit.** `Profile::new` checks that each loop closes and that its curves lie
in one plane. It does not check that a loop avoids crossing itself, that the
holes avoid the outer loop and each other, or that each hole lies inside the
outer loop. Such a profile is accepted, and its signed area, orientation and
every later step that relies on a simple region are then wrong. `extrude_solid`
and `extrude_sheet` build a body from it that crosses itself, and
`validate_geometry` does not look for that. Only a hole that leaves the box round
the outer loop is refused, as `ExtrudeError::Invalid`, and only for a solid. The
box is larger than the loop where the loop has arcs or splines (next entry).

**When it matters.** As soon as a profile comes from imported or sketched
curves, rather than from a caller who built them to be simple.

**Options**

1. **A pairwise intersection test on the p-curves.** Recommended. It needs curve
   against curve intersection in 2D, which no task provides yet (plan.md's
   self-crossing check waits for phase 5's intersection code), and a
   point-in-loop test for each hole, as P5-18 does for faces; it costs a pass
   over every pair of edges.
2. **Leave it to the caller.** Cheapest; a bad profile is found only when a
   boolean fails.

**Source.** PR #183, task P4-9 part 1 (the plan says it is not checked), and
P4-23 for the bodies.

### A hole past an outer loop with arcs can be accepted

**Limit.** The cap takes each arc's whole circle, and each spline's control
points, so it can be far larger than the outer loop, above all for a nearly
straight arc. A hole outside the loop but on that cap gives a solid that passes
`validate_geometry`. With an outer square of side 10 whose bottom side is an arc
of sagitta 0.1, `extrude_solid` accepts a hole of radius 2 centred at (20, 5).

**When it matters.** For a profile with holes from imported or sketched curves.

**Options**

1. **The pairwise test of the entry above,** which finds every hole outside the
   outer loop. Recommended.
2. **A box of the arc itself instead of its whole circle.** It narrows the gap
   but does not close it: the box round a loop is not the loop.

**Cost.** Option 2 is a change to `cap` in `crates/kernel/src/moved_profile.rs`,
with tests.

**Source.** PR #395; found by the release 8 stress test.

### Planarity is tested at control points

**Limit.** Each control point must be strictly under a tenth of the linear
tolerance from the plane. The control points bound the curve, so every point of
it is, but the converse fails: a circle tilted a little off the plane has its own
points within the limit while a control point at a corner, up to `sqrt(2)` times
as far out, is not. A spline's control points can be further out than the
spline, so a spline that stays within the limit can be refused.

**When it matters.** For imported flat faces whose arcs are slightly tilted, or
splines with control points out of the plane that cancel.

**Options**

1. **Keep it.** Recommended: it is the rule `from_circle_on_plane` uses, it is
   cheap, and it never accepts a curve that is too far out.
2. **The exact maximum of an arc's height, and sampling for splines.** Accepts
   more, but a second rule beside P4-1's, and sampling has no bound between
   samples.
3. **Raise `PLANARITY_FRACTION`.** One constant in `crates/construct/src/profile.rs`,
   if real faces are refused.

**Source.** PR #183, task P4-9 part 1.

### Spline area and perimeter by quadrature

**Limit.** The area and perimeter of a spline edge are summed by Gauss-Legendre
over each knot span, with 16 points or the degree if more. That is exact for the
area of a polynomial spline, but a rational spline, or a perimeter (the integrand
is `|p'|`, not a polynomial), is close to rounding only where the curve is smooth
over a span. A span with strongly uneven weights, or where the velocity nearly
vanishes, loses digits, and the loop's area can then be off by more than its
sign's margin.

**When it matters.** When the area of a spline loop sits near the threshold
`perimeter * linear tolerance`, or a rational spline has a weight ratio of many
orders of magnitude within one span.

**Options**

1. **Keep it.** Recommended: the error is far below the threshold for any loop
   the threshold does not already refuse.
2. **Adaptive quadrature**, splitting a span until two rules agree. Gives a bound
   to report, and costs a stopping rule that the result depends on.
3. **Closed forms** by splitting a rational curve into Bezier pieces and
   integrating each exactly. Exact for the area, but long, and not for the
   perimeter.

**Source.** PR #186, task P4-9 part 2.

### A reversed full-turn circle can end a rounding short of `-s`

**Limit.** Reversing a clockwise circle on `[s, e]` negates its domain, but a
full turn accepted as `e <= s + TAU` can come out of negation a rounding longer
than `Circle::new` accepts. Its end is then cut back to `-e + TAU`, so `-s` is
outside the reversed domain and only the end point, within the linear
tolerance, stands for the original's point at `s`. About one start in six on a
sweep does this.

**When it matters.** For a caller that maps a parameter of the original curve
to the reversed one as `-t` at the very end of a full turn, for example a
vertex parameter carried across a reversal.

**Options**

1. **Keep it and document it.** Recommended: the point is the same within
   tolerance, and the full-turn limit stays as G3 set it.
2. **Make the full-turn check symmetric** in `check_at_most_full_turn`: refuse
   only if both `end > start + TAU` and `start < end - TAU`. That set is closed
   under negation, so the reversal could take `[-e, -s]` exactly. It widens what
   every angular domain accepts (circles, cylinders, cones, tori) by a rounding,
   and the test `a_full_turn_circle_domain_reverses_whatever_its_start` pins
   `end <= start + TAU` on the reversed domain, so it would change.
3. **Clamp the parameter at the call site**, `-t` cut into the domain, which is
   what `ParameterRange::check` asks of a caller whose parameter drifted.

**Cost.** Option 2 is two lines in `crates/geometry/src/parameter_range.rs`
and the reversal in `crates/construct/src/profile.rs`, plus a test change.

**Source.** Freeze stress finding profile-rules-1 on 1a180ef, in PR #190.

### Reflections that overflow in one frame step

**Limit.** `double_reflection` finds the mirror's squared length with a dot
product. For a chord longer than about 1.3e154 mm that overflows to infinity,
and `reflect` then multiplies by `2 / inf = 0`: the reflection is skipped
without an error, and the new `x` is wrong. A zero mirror is the only case
`reflect` checks for.

**When it matters.** Only for a path with a step that long, far beyond
`MAX_MM` (1e6 mm, the largest size the test bodies use) and beyond any
coordinate the kernel is meant to carry.

**Options**

1. **Scale the mirror by its largest component** before squaring, so the
   squared length is at least 1 and at most 3. A reflection depends on the
   mirror's direction only, so the result is the same where the old one was
   finite, and right where it was not. Recommended.
2. **Return `FrameError::Geometry(GeometryError::Overflow)`** when the squared
   length is not finite. Honest, and one comparison, but it refuses a path the
   frames could follow.
3. **Leave it.** The sizes are far outside the kernel's range.

**Cost.** Option 1 is a few lines in `reflect` in `crates/construct/src/frames.rs`,
and it can change the last bit of a frame for chords near 1e154, so the
bit-for-bit tests would need a case at that size, not a changed value.

**Source.** Freeze stress test on 1a180ef (finding FB-1), PR #193.

### A full-turn circle of a very large radius is refused as a gap

**Limit.** A full-turn circle in a profile ends at `sin(TAU) * radius`, about
`-2.4e-16 * radius`, from where it starts, because `TAU` is not `2 pi`. At a
radius of about 4e10 mm that is the linear tolerance (1e-5), and `Profile::new`
refuses the loop with `ConstructError::Gap`, though the circle is closed.

**When it matters.** Only for a circle some 40,000 times larger than `MAX_MM`
(1e6 mm), the largest size the test bodies use. No part has one.

**Options**

1. **Leave it.** Recommended: the refusal is honest and named, and no real part
   is that large.
2. **Treat a domain of exactly one turn as closed** in `check_closed` in
   `crates/construct/src/profile.rs`: a circle whose `end - start` is `TAU`
   joins to itself, whatever its evaluation gives at the end. It is a special
   case in the join check.
3. **Evaluate the end of a full turn as the start** in `Circle::evaluate`, which
   changes a shape's answer for every caller.

**Cost.** Option 2 is a few lines and a test at the radius.

**Source.** Freeze stress test on 1a180ef (finding profile-rules-2), PR #193.

### Knots far from zero are not merged

**Limit.** `make_compatible` merges knots closer than `KNOT_MERGE_FRACTION` (2^-44)
times the common domain's length. When the domain starts far from zero, with
`|c|` above about `2^8 (d - c)`, one ulp of a knot is already at least that
limit, so near knots stay apart, as they would with exact comparison.

**When it matters.** For sections split from a long curve, or a first section
whose domain is far from zero, with other sections' knots an ulp or two apart.
`knot_merge.rs` has a case on `[2^19, 2^20]` that still merges; merging stops
only past the ratio above.

**Options**

1. **A limit of `max(KNOT_MERGE_FRACTION * (d - c), 4 ulp(max(|c|, |d|)))`.**
   Recommended. At worst it moves a knot by a few ulps of its own size.
2. **Map the common domain toward zero.** The P4-10 decision on the common
   domain rejected this, since it changes the first curve's parameter.

**Cost.** Option 1 is one line in `crates/construct/src/compatible.rs` and a
re-run of the measurement in `knot_limit.rs`.

**Source.** Task P4-10, part b (the knot merge limit).

### Merging knots has no bound on the change of shape

**Limit.** `CompatibleCurve::knot_shift` is a distance in the parameter. The
change of the curve that the move causes is not returned. It was measured at
no more than `5.34 * size * 2^-44` for degrees 1 to 8 on two control polygons
(3.2e-7 mm at a 2^20 mm model), not proved for every curve. Those polygons had
knots a quarter of the domain apart. The change grows as the curve's own knots
get closer: at degree 1 it is about the jump between neighbouring control points
times `knot_shift` over the knot spacing. A stress test found 2.2e-10 mm at size
20, on a curve of degree 1 with knots 0.0018 of the domain apart.

**When it matters.** A curve with a large jump between control points whose
knots are close together, a model far larger than 2^20 mm, or a degree above 8.
By the degree 1 estimate, a jump of 2^20 mm between knots 0.001 of the domain
apart could move by about 6e-5 mm, over the default linear tolerance.

**Options**

1. **Bound it from the control polygon and the moved span**, as
   `DegreeElevation::bound` does for elevation. Recommended.
2. **Measure it by sampling** the curve before and after. Cheap, but not a
   bound.

**Cost.** Option 1 needs a derivation and a field next to `knot_shift`, which
breaks no caller since `CompatibleCurve` is `#[non_exhaustive]`. Option 2 is a
loop in `make_compatible`.

**Source.** Task P4-10, part b (the knot merge limit).

### A ruled surface between coincident curves has no area

**Limit.** `ruled_surface` does not refuse two curves that coincide. It returns a
surface whose rulings all have length 0, so its normal is undefined everywhere.

**When it matters.** When a loft or a sweep is built from sections the caller
meant to be apart.

**Options**

1. **Leave it to the checks in P4-13 and P4-28** that sections are apart.
   Recommended: those tasks hold the tolerance and the context. `loft_sections`
   refuses such sections (`SectionsTooClose`), and `loft_solid` a corner that two
   of them share (`CornersMeet`).
2. **Refuse in `ruled_surface`**, with a new `ConstructError` variant. The variant
   breaks no caller, since `ConstructError` is `#[non_exhaustive]`.

**Cost.** Option 1 is nothing here. Option 2 is one variant and a distance
check.

**Source.** Task P4-10, part c (ruled surfaces).

### Near-ties along one smooth segment are refused

**Limit.** A closed section of one smooth segment is started at the nearest point
of the curve to the previous section's start (after moving the centres together).
Two such points that are equally near, to within the linear tolerance, and apart
by at least the linear tolerance, are refused as `AmbiguousStart`. On a segment
there is no exact tie to take the smaller of, as there is between the joints of
a polygon, because the nearest points come from Newton's method and are not known
to the bit.

**When it matters.** A section whose start is on the axis of symmetry of the
previous one's shape, such as a circle against an ellipse whose start is on its
axis.

**Options**

1. **Refuse**, as now. The caller chooses with `as_given`, or by moving the start
   first. Recommended until a case turns up.
2. **Prefer the point nearer to the given start**, a rule that depends on the
   caller's input and not on rounding.
3. **Find the closest point exactly for polynomial curves**, so that a tie is
   exact and the smaller parameter can win.

**Cost.** Option 2 is a comparison in `smooth.rs`. Option 3 needs a root finder
for polynomials in exact arithmetic.

**Source.** Task P4-11, part 4.

### Lining up sections compares joints in exact arithmetic, quadratically

**Limit.** A closed section of `n` segments is compared at each of `n` shifts, and
each comparison sums `n` dot products in exact integers, so a section costs about
`n^2` exact products. A section of a few hundred segments is fast; coordinates
whose exponents are far apart (a very large and a very small one) make the
integers long.

**When it matters.** Sections of thousands of segments.

**Options**

1. **A float filter first**, as `coincident` has: the sums in `f64` with an error
   bound decide most shifts, and the exact sums only the close ones. Recommended.
2. **A correlation by FFT**, which finds all `n` sums in `n log n` but loses the
   exact tie.

**Cost.** Option 1 is a filter in `numeric::compare_dot_sums` and its error
analysis. Option 2 is a new algorithm and gives up the exact tie rule.

**Source.** Task P4-11, part 1.

### The area and centre of a rational segment are by quadrature

**Limit.** The vector area, the perimeter and the arc-length centre that line up
the sections are exact up to rounding for degree-1 segments (summed leg by leg),
and by Gauss-Legendre with 16 points per knot span, or the degree if higher, for
the rest. For a rational curve that is the accuracy of a smooth integrand, not a
bound. So the edge of the area test (`area < perimeter * linear`) and the centring
of a section of one segment depend on rounding, and on the quadrature.

**When it matters.** A closed section whose area is within the quadrature error of
`perimeter * linear`, or whose weights vary very much within a span.

**Options**

1. **Leave it.** The edge is arbitrary anyway, and the error of the rule is far
   under the tolerances in use. Recommended.
2. **Integrate the area of a rational span in closed form**, or with a rule whose
   order follows the weights.

**Cost.** Option 2 is a derivation per degree.

**Source.** Task P4-11, part 3.

### `ConstructError` has two variants for a segment count that differs from section 0

**Limit.** `SegmentCount` (from `line_up_sections`) and `SegmentCountMismatch`
(from `loft_sections`) both say that section `section` has `found` segments
where section 0 has `expected`. They were added by separate PRs and kept apart
so that neither side's tests changed.

**When it matters.** A caller that handles a count mismatch has to match both
variants, and nothing tells it that they mean the same.

**Options**

1. **Merge them into one variant.** Recommended: one meaning, one name. Removing a
   variant is a breaking change to code that names it.
2. **Keep both**, and say in their docs that they are the same case.

**Cost.** Option 1 changes the two producers in crates/construct/src/sections.rs
and loft.rs, the error's `Display` and the tests that name either variant.
Option 2 is two doc lines.

**Source.** PRs #236 (`SegmentCount`) and #238 (`SegmentCountMismatch`).

## Operations

### The change report names faces, edges and vertices only

**Limit.** A report has no entries for loops, halfedges and shells, so a
caller cannot ask what became of a loop.

**When it matters.** When a feature needs to follow a loop, for example the
inner profile of a sketch through an edit.

**Options**

1. **Work it out from the faces and edges** when asked. Recommended, since a
   loop is a face and its edges in order.
2. **Entries for loops**, which every operation would then have to write.

**Cost.** Option 1 is a function beside the report. Option 2 changes
design.md and every operation.

**Source.** PR 164.

### A change report is checked by IDs, not by geometry

**Limit.** `Report::check` proves that every entity is accounted for. It does
not check that a piece lies on the entity it names, or that a kept entity is
unchanged.

**When it matters.** When an operation has a bug that writes a wrong but
complete report.

**Options**

1. **A geometric check in each operation's own tests.** Recommended.
2. **A checker that takes the bodies** and compares shapes. It needs a
   tolerance, where the check is now exact, and the operands, which the
   operation has consumed.

**Cost.** Option 1 is part of testing each operation. Option 2 is a task of
its own.

**Source.** PR 164.

### Joined reports cannot merge what the first step made

**Limit.** `Report::join` fails with `JoinError::MergedFromMade` when the
second step merges an entity that the first step made, because it cannot know
the role of the merged one.

**When it matters.** When an operation made of several steps merges its own
new faces at the end, for example two caps on one plane.

**Options**

1. **The second step says `Made`**, with a role, and marks the sources
   removed. Recommended; it works today.
2. **A function passed to `join`** that picks the role from those of the
   sources.

**Cost.** Option 1 is nothing here. Option 2 is one more argument, and a rule
for a merge of a made entity with one of an operand.

**Source.** PR #171.

### Joining reports takes time cubic in the worst case

**Limit.** `Report::join` copies, for each entity the second step made, the
sources and request indices of every made entity it names. With `n` made
entities in each step, each naming all `n` of the other step and `n` request
indices, that is `n^3` work: about half a second at `n = 400` in release.

**When it matters.** Only for a step that makes hundreds of entities, each
from hundreds of others. Real operations name a few sources and a few request
indices per entity, which makes the join close to linear.

**Options**

1. **Leave it** until a profile shows the join. Recommended.
2. **Work out each first-step entity's sources and request indices once** per
   join and share them, which makes the copy the only cost left.

**Cost.** Option 2 is a cache inside `join` in `crates/kernel/src/join.rs`,
with no change to the API.

**Source.** PR #171.

### A stack of layers that folds back passes every check

**Limit.** `build_layered` takes its rings in the order given. If a ring lies
back past an earlier one (at heights 0, 5 and 3, say), the layers overlap, and
neither the builder, `Body::validate` nor `Body::validate_geometry` finds it.
The volume can still be positive: here it is 3 times the outline's area. In
the same way, a sheet on a ring of two straight edges between the same two
points is two faces back to back, and it passes too.

`loft_solid` and `loft_sheet` do not find it either. They take the sections in
the order given and refuse only a loft with next to nothing inside
(`NoInside`), so one that folds back, crosses itself, or ends on its own first
section with the corners moved round is built, and its volume counts the parts
that are turned the other way as negative. The one crossing that `loft_solid` does
refuse is of a side through one of its caps (`CrossesCap`).

**When it matters.** When a caller gives sections out of order, or a sweep's
path turns back on itself within the width of its profile.

**Options**

1. **Each caller puts its rings in order**, and refuses the input it cannot
   order. Recommended, since only the caller knows which way its stack goes.
2. **A check that a body does not cross itself.** It finds the other causes
   too, but needs phase 5's intersection code (S3 in plan.md leaves it out
   for that reason).

**Cost.** Option 1 is a comparison of heights or parameters in each operation.
Option 2 is a task of its own.

**Source.** P4-21, the PR that adds `LayeredGeometry::with_layer`
(`a_stack_that_folds_back_passes_the_checks` in
`crates/kernel/tests/layered_stack.rs`). A sheet passes too, and has no volume
to look at (`a_sheet_that_folds_back_passes_the_checks` in
`crates/kernel/tests/layered_sheet.rs`).

### Only the crate itself can give a layered body holes

**Limit.** `LayeredGeometry::with_hole` is private to `kernel`. A caller of
`build_layered` outside it cannot make a body with a tunnel, though `extrude_solid`
does. A list of the wrong length in a hole is a `LayeredError::WrongCount` that
does not say which hole.

**When it matters.** When a caller builds its own rings and wants holes in them. No
task asks for it: P4-30, which sweeps profiles with holes, is inside the crate.

**Option.** Make `with_hole` public, with a public type for the rings and sides of a
hole or a list of layers as it takes now, and give `WrongCount` and
`TooFewSegments` a field for the hole. Both variants are `#[non_exhaustive]`, so
all of that adds to the API and breaks nobody.

**Source.** P4-23.

### Only the crate itself can end a layered body at a point

**Limit.** `LayeredRing::apex` is private to `kernel`. A caller of `build_layered`
outside it cannot start or end a stack at a point, though `loft_solid` and
`loft_sheet` do. The ring has no edges, so a stack with a hole cannot have one:
`build_layered` refuses it with `LayeredError::WrongCount`, which then says that no
point was expected.

**When it matters.** When a caller builds its own rings and wants a cone or a pyramid
from them. No task asks for it: the revolved cone and sphere of P4-27 are inside the
crate.

**Option.** Make `apex` public, with a public way to make the collapsed-side marker
of a side, which is `CollapsedSideMarker` already. `LayeredRing` and `LayeredPart`
are `#[non_exhaustive]`, so that adds to the API and breaks nobody.

**Source.** P4-29, parts 1 and 2.

### A layered sheet is always a closed band

**Limit.** The rings of `build_layered` close: the last edge runs back to point
0. So a sheet made with `LayeredGeometry::sheet` is a tube with two open ends,
and one from open sections, such as a ruled patch between two arcs, cannot be
built. A list with one more point than edges is refused with
`LayeredError::WrongCount`.

**When it matters.** For a loft of open sections, whose surfaces `loft` in
`construct` already makes. `loft_sheet` refuses them with
`LoftError::OpenSections`.

**Options**

1. **A second constructor for a ring that does not close**, with `n + 1` points
   and `n + 1` uprights for `n` edges. Recommended when an operation needs it:
   it breaks no caller. One layer after another, the sheet has
   `V = (n + 1)(m + 1)`, `E = n(m + 1) + (n + 1)m`, `F = nm` and `2n + 2m` free
   halfedges, in one cycle.
2. **Leave it to the caller**, which removes one side of each layer from a
   closed band with `Body::remove_faces`. It has to make up those sides first,
   and to take their entries out of the report.

**Cost.** Option 1 is a second order of operators beside the one there, with
its own tests, about 100 lines.

**Source.** P4-21, the PR that adds `LayeredGeometry::sheet`
(`crates/kernel/src/layered.rs`).

### A loft whose sections are all in one plane is refused as a sheet too

**Limit.** The front of a lofted sheet is the outside of the solid that its
sections would make. A sheet between a small and a large square in one plane is a
flat frame that has no outside, so `loft_sheet` refuses it with
`LoftError::NoInside`, as `loft_solid` does. So does one whose volume is under the
area of its sides times the linear tolerance.

**When it matters.** For a flat face with a hole, made as a loft.

**Options**

1. **Leave it.** Recommended: a planar face with a hole is one `Plane` face, and
   not a ring of spline sides.
2. **Take the front of such a sheet from the direction of its first section.** It
   can be added without breaking a caller, but then the front of a loft that is
   almost flat follows another rule than that of one a little higher.

**Cost.** Option 2 is a few lines in `crates/kernel/src/loft.rs` and a rule to
explain.

**Source.** Task P4-28, the PR that adds `loft_sheet`.

### A smooth joint that sections pass at different speeds is refused as a crease

**Limit.** A side of a loft is one face, so it may not have a crease inside. Where
a segment is made of two smooth pieces that meet at one parameter, each section
has a speed on either side of the joint. If the speeds are in another proportion
in another section, and the tangents there differ, the surface between the
sections has a crease along the joint, though every section is smooth.
`loft_solid` and `loft_sheet` then return `LoftError::Crease`.

**When it matters.** For sections made by joining curves, such as an arc and a line
as one spline. Two sections from the same construction have the same proportions
and pass.

**Options**

1. **The caller cuts the sections there** with `split_sections_at`, and gets an
   edge along the crease. Recommended, and what the documentation says. Each
   section needs the same weight at its start and at every cut, as all sections
   without weights have. Else `loft_sections` refuses it with `UnequalEndWeights`.
2. **The loft cuts every section at such a joint itself.** The report then names
   more segments than the caller gave, and needs a map back.
3. **Change the parameters of the sections** so that the speeds agree. That raises
   the degree, or makes the sections approximate.

**Cost.** Option 2 is a call to `split_sections_at` with the parameters that
`find_surface_creases` gives, and the map.

**Source.** Task P4-28, the PR that adds `loft_solid`
(`a_crease_between_smooth_sections_is_refused` in
`crates/kernel/tests/loft_boundaries.rs`).

### Circles that start apart are refused as a crease in a smooth loft

**Limit.** A spline circle is four arcs. Its weights are 1 where two arcs meet and
fall to about 0.71 between, so they have a corner at each meeting. A loft
interpolates in weighted coordinates, and it is smooth in those only if every
section has such corners at the same parameters. `line_up_sections` moves the start
of a whole circle to the point nearest to the start before it. Unless it moves by
whole quarters, the corners end up elsewhere. A smooth loft through three or more
sections then has a crease at each corner, and `loft_solid` and `loft_sheet` return
`LoftError::Crease`. With radii of 2, 1 and 2 mm and the middle circle turned by 1 to
359 whole degrees, all but the three quarters are refused, for about 0.1 rad.
Circles in planes that are tilted to each other are refused even if their starts
match, unless the start is in the plane of the bend or square to it. A ruled loft,
or one of two sections, has no crease: there the corner only shifts points along the
straight lines.

**When it matters.** For smooth tubes and vases through circles, unless all circles
are in parallel planes and start in the same direction.

**Options**

1. **The caller gives the circles starts that match and sets `as_given`**, as the
   documentation says. Recommended until callers meet the error often.
2. **Make the weights of each section smooth before the fit.** Multiplying a
   section's weights and weighted points by the same function of the parameter
   changes no point of the curve. With one of degree 2 in each span, a circle's
   corners go away and its degree rises from 2 to 4. This helps all sections with
   weights, and has not been tried.
3. **Line up circles by turning their control points**, and not by moving the start
   along the curve. It needs to know that a section is a circle, which a spline does
   not say.

**Cost.** Option 2 is a step in `make_compatible` or `loft_sections`, with more
control points in every such loft. Option 3 needs a section type for circles.

**Source.** Task P4-28, the PR that adds `loft_solid`
(`a_smooth_loft_of_circles_that_start_apart_has_a_crease` and
`a_bent_tube_of_circles_is_lofted_as_given` in
`crates/kernel/tests/loft_boundaries.rs`).

### A circle among splines without weights is refused as a crease

**Limit.** A smooth loft through three or more sections, where one is a spline
circle (weighted) and others are splines without weights, has a crease of about
0.1 rad at the circle's quarters, though every section is smooth. It is the
cause of the entry above, met without any start being moved. `loft_solid` and
`loft_sheet` return `LoftError::Crease`. `construct`'s `loft` and
`loft_with_ends` give the creased surface with nothing said. Two sections, or
sections that are all alike, are lofted.

**When it matters.** A smooth loft that starts on a round edge, of a hole or a
boss, and goes on through fitted sections. The validation case of P4-33 is one,
and uses fitted circles for that reason.

**Options**

1. **Make the weights of each section smooth before the fit** (option 2 of the
   entry above). Recommended: it mends both.
2. **The caller fits the circle too**, to a spline without weights. It is then
   round only within the fit's tolerance.

**Cost.** As in the entry above.

**Source.** P4-33 (`a_circle_among_splines_without_weights_is_refused_as_a_crease`
in `crates/kernel/tests/corpus_hard_inputs.rs`).

### A crease beside a very short leg can stay inside a loft's side

**Limit.** `loft_solid` and `loft_sheet` look for creases by comparing the normals on
the two sides of each knot line. Two things can hide one, both only beside a short
leg of the control net:

- where a leg is so short that the normal on it is undefined, the line is not
  looked at. In a segment of degree 1 with knots 0, 1, 2 and so on, a right-angled
  corner beside a leg of 5e-6 mm is let through, at the default tolerance;
- the limit is raised to the angle that rounding can cause there. It is 1.4e-4 rad
  (0.008 degrees) beside a leg of 1e-4 mm that is 1 km from the origin, and 0.14 rad
  (8 degrees) beside the shortest leg that counts, 1e-7 mm.

**When it matters.** For sections with points almost on top of each other, as an
imported or fitted curve can have.

**Options**

1. **The caller takes out such points.** Recommended: they are closer together than
   the tolerance, or nearly.
2. **Compare the normals before and after a short span**, and not those on it.

**Cost.** Option 2 is a change to `find_surface_creases` in
`crates/nurbs/src/crease.rs`, which other callers use too.

`line_up_sections` uses the same limit where a section of one closed curve ends,
to tell a crease from rounding. A real crease under it does not keep the start,
and is then inside the curve. It also does not see the whole surface, only the
section's own curve.

A start a rounding length from one of the circle's own knots has a leg at the closing
joint that is less than a hundredth of the linear tolerance, so it is left out of the
limit. Its tangent is all rounding, so the start is kept as a crease, and the loft is
twisted with no error. It is narrow: a circle of 9.96 mm radius, up to 1e4 mm from the
origin on each axis, started 1e-12 of its domain from a knot, is lofted with a volume of
2068 mm3 and not 6210, and `validate_geometry` passes. About 6 in 8,000 such sections.
Counting such a leg would let a real crease on a short leg through, which a test of
this PR (`a_leg_under_a_hundredth_of_the_linear_tolerance_allows_no_rounding`) rules out.
Options: 1. the caller does not start a circle that close to a knot (recommended);
2. refuse a start whose closing leg is shorter than the rounding of the points.

**Source.** Task P4-28, the PR that adds `loft_solid` (`rounding_at` in
`crates/kernel/src/loft.rs`, `joint_rounding` in
`crates/construct/src/sections/smooth.rs`).

### Each operation runs on one thread

**Limit.** The kernel starts no thread, and no operation has an option to use
more than one core. The tests fill every core only because the test runner runs
many of them at once. Separate operations can run side by side on a caller's own
threads: bodies, profiles, curves, surfaces, ID sources, options, results and
errors are `Send` and `Sync`. Of the public types only `PathFrames` and
`BoundarySide` are not, since they borrow a `&dyn Curve` or `&dyn Surface`; each
thread makes its own.
Operations that share an `IdSource` get IDs that differ, but which numbers they
get depends on the timing.

**When it matters.** When one operation is large: a boolean between bodies with
many faces, meshing many faces, or many fits.

**Options**

1. **`std::thread::scope` over independent pieces**, such as pairs of faces, in
   the operations that a measurement shows to be slow. The caller gives the
   number of threads, and the default stays 1. Recommended: no dependency, and
   it can borrow the bodies. It starts its threads on every call, so it pays
   only for long work, and sharing out uneven pieces is ours to write.
2. **`rayon`** (MIT or Apache-2.0, which the licence rule allows). It shares out
   uneven and nested work well and keeps its threads. It brings five more crates,
   and its default pool is one for the whole process, which design.md's rule
   against global state rules out, so the kernel would have to make its own.
3. **Leave it to the caller**, as today. That never makes one operation faster.

With option 1 or 2 the result has to be the same bit by bit for every number of
threads: the pieces are put back in a fixed order before anything is added up or
gets an ID, and of several errors the first in that order is returned. The owner
has agreed that this comes later, once the booleans of phase 5 are in.

**Cost.** Option 1 is a helper of its own, a setter on the options of each
operation that uses it, and tests that compare one thread with several.

**Source.** The PR that adds `crates/kernel/tests/threads.rs`, which checks that
the types cross threads and that extrusions side by side give the same bodies.
[rayon 1.12.0](https://crates.io/crates/rayon/1.12.0) and its
[global pool](https://docs.rs/rayon/1.12.0/rayon/struct.ThreadPoolBuilder.html).

## CI

**Limit.** Two parts of CI rest on lists kept by hand. The docs-only skip in the `changes` job treats every file under `docs/` except `docs/usage.md`, and every top-level `*.md` except `README.md`, as prose that no build or test reads. The crate groups that split the macOS, i686 and Windows jobs are written out in `.github/workflows/ci.yml`. A prose file that a test starts to read, or a crate left out of a group, is not noticed by the skip; the group list is checked by the `check` job.

**When it matters.** When a test or doctest reads a second file under `docs/` or a top-level `.md` file: a PR that changes only that file would skip the tests that depend on it and pass. Adding a crate is caught by the `check` job, which fails until the crate is in a group for each OS.

**Options**

1. **Keep the lists** and update the pattern when a doc starts feeding the build. Recommended while there is one such file (`docs/usage.md`).
2. **Ask cargo which files the build reads** (for example from the doctest sources and `include_str!` paths) and skip only when none changed.
3. **Run the tests on every PR** and drop the skip, at the cost of the docs-only PRs' CI time.

**Cost.** Option 1 is a line in the `changes` job of `.github/workflows/ci.yml`, a protected file, so it needs the owner's OK. Option 2 is a small script in the same job.

**Source.** PR #195.

### The nightly run repeats the tests on 64-bit Linux only

**Limit.** To find flaky tests, the nightly run repeats the whole suite ten times, on 64-bit Linux and without optimising for release. A test that is flaky only on Windows, macOS or 32-bit Linux, or only in release mode, is not repeated there. Doctests are not repeated either, because nextest does not run them. Ten rounds also miss rare failures: a test that fails once in 100 runs shows in about one night in ten.

**When it matters.** When a test fails now and then on one of the other systems, or in CI after quiet nights.

**Options**

1. **Leave it.** Recommended until such a test shows up.
2. **Repeat the suite on Windows and 32-bit Linux too**, split by crate group as in CI.
3. **Run more rounds** on Linux. Each one adds about a minute.

**Cost.** Options 2 and 3 change `.github/workflows/nightly.yml`, a protected file, so they need the owner's OK. Option 2 adds several jobs to each night.

**Source.** PR #398.

### A flaky test that passes the next night no longer holds back a release

**Limit.** A failure in the nightly run's ten rounds holds back the `nightly-good` tag for that night only. The next night starts afresh and knows nothing of it. If that night passes, the commit gets its tag, and the report closes the nightly issue, whether or not the test was fixed. A test that fails once in 100 runs passes the next night about nine times in ten.

**When it matters.** When nobody acts on the night's report before the next night, and a release then goes out with the flaky test in it.

**Options**

1. **Leave it**, and make an issue for each flaky test that the report names. Recommended while flaky tests are rare.
2. **Hold back the tag until the test is fixed.** The report opens an issue for each flaky test, and the `tag` job waits until these issues are closed. A release then waits for a person to close them.
3. **Ask for more than one good night** for the tag. It only makes a miss less likely, and every release waits longer.

**Cost.** Options 2 and 3 change `.github/workflows/nightly.yml`, a protected file, so they need the owner's OK.

**Source.** PR #398.

### A nightly mutation shard can reach its time limit

**Limit.** Each of the nightly run's sixteen mutation shards has 300 minutes. They check the library code changed since the last completed mutation run, so the work grows with that change. `.cargo/mutants.toml` makes the slowest tests run faster, but puts no bound on the number of mutants. A shard that reaches the limit fails: no `nightly-good` tag is made, and the next night starts from the same commit with as much to check or more.

**When it matters.** When much code merges between two completed mutation runs, as before a release, since `main`'s gate needs the tag.

**Options**

1. **Still more shards in the nightly workflow.** Recommended if sixteen come near the limit: each shard then has fewer mutants, though each still pays for its own setup and first test run. GitHub's free plan runs at most 20 jobs at a time, for the whole organisation, so at most a few more fit, and they leave less room for other checks.
2. **A longer time limit.** A job on GitHub's runners can run for [6 hours](https://docs.github.com/en/actions/reference/limits), so this gains at most one hour.
3. **Leave it.** No change goes unchecked, but after a timeout the next night has no less to do.

**Cost.** Options 1 and 2 change `.github/workflows/nightly.yml`, a protected file, so they need the owner's OK. The scheduled run reads that file from `main`, so the change counts only once it is there.

**Source.** PR #422; PR #434 went from three shards to six, PR #464 to twelve, and PR #476 to sixteen.

### The merge queue trusts a record that a collaborator could fake

**Limit.** The queue skips its tests when the pull request's own run recorded that it passed on the same files. The record is the name of a job, so the workflow file of that run writes it. A run as GitHub's REST API describes it does not clearly say which base branch it was merged with. Someone who can push branches could open a pull request into a branch of their own with an edited workflow, get a false record there, and then point the pull request at `gpullela/dev`. The diff would not show the edited workflow.

**When it matters.** When someone who is not trusted with CI can push branches. For the accounts that can push today it should add no new power: they can already edit the workflow in a pull request. By GitHub's docs they can also run a workflow of their own that is allowed to write checks and reports a passing `dev gate` (not tried).

**Options**

1. **Leave it.** Recommended while only trusted accounts can push.
2. **Sign the record** with GitHub's [attestations](https://docs.github.com/en/actions/concepts/security/artifact-attestations). The signature names the workflow and the commit it ran from. It needs one more action and two write permissions.
3. **Turn the skip off**, by removing the `proof` step of the `changes` job.

**Cost.** Options 2 and 3 change `.github/workflows/ci.yml`, a protected file, so they need the owner's OK.

**Source.** PR #394.

### The Scorecard action's container is pinned by tag, and its report leaves out some checks

**Limit.** `.github/workflows/scorecard.yml` pins `ossf/scorecard-action` to a commit, but that commit's `action.yaml` runs the container `ghcr.io/ossf/scorecard-action:v2.6.0`, named by a tag that its publisher could move. The report is SARIF, which has findings only for the checks that scored below their threshold: a check that passed and one that Scorecard could not decide look the same, and `Contributors` and `Signed-Releases` are off in the action's policy file. The experimental `SBOM` and `Webhooks` checks are off by default and cannot be turned on with SARIF: the policy file does not list them, and the action stops with an error on a check it does not list.

**When it matters.** If that image is ever replaced or removed (it was unavailable for some hours on 2026-11-24, [issue 1752](https://github.com/ossf/scorecard-action/issues/1752)): a removed image only fails the run; with a replaced one, the job's `GITHUB_TOKEN` can write code scanning alerts and nothing else, and `cache-mode: none` keeps the job out of the caches CI restores. And if someone wants the full score, or needs to know that a check was skipped rather than passed.

**Options**

1. **Leave it**, and move the pin with each Scorecard release. Recommended: it is the setup its authors publish.
2. **Write JSON instead of SARIF**, which lists every check that ran, with its score, and also works with the two experimental checks. Code scanning takes only SARIF, so its alerts would go, or the action would run twice.
3. **Run the container by its digest**, without the action. It pins the bytes, but the action's inputs have to be passed by hand.

**Cost.** Each is a few lines in the workflow, a protected file, so it needs the owner's OK.

**Source.** PR #374 (`.github/workflows/scorecard.yml`); [action.yaml](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/action.yaml) and [the policy file](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/policies/template.yml) at v2.6.0; [sarif.go](https://github.com/ossf/scorecard/blob/v5.7.0/pkg/scorecard/sarif.go) at v5.7.0.

### Errors from `make_compatible` inside a loft name the section, not the segment

**Limit.** `loft` calls `make_compatible` on each segment's column of curves, so
an error such as `UnequalEndWeights { index }` names the section but not the
segment it was found in.

**When it matters.** A loft of many segments with one bad curve: the caller
looks through the segments of that section.

**Options**

1. **Leave it.** Recommended: the section is enough to find the curve when
   segments are few, and a wrapper would double every `make_compatible` variant.
2. **Wrap the error** with the segment, a new `ConstructError` variant or a
   field on each, which is breaking for a `match` that lists every variant.

**Cost.** Option 1 is nothing. Option 2 is one variant and a `map_err`.

**Source.** Task P4-13, part b.

### Section distance is a control-point distance

**Limit.** The distance between two sections, which gives their parameters and
the check against sections that are too close, is the largest distance between
corresponding control points. With weights that differ, that is not a bound on
the distance between the curves themselves.

**When it matters.** Sections of very different weights whose control polygons
are further apart than the curves are, which changes the parameters a little,
or two sections whose curves touch while their polygons do not.

**Options**

1. **Leave it.** Recommended: it is cheap, exact, and the same for every
   segment.
2. **Sample the curves** and take the largest distance, which costs evaluations
   and a choice of sample count.

**Cost.** Option 1 is nothing. Option 2 is one function, `section_distances` in
crates/construct/src/loft.rs.

**Source.** Task P4-13, part b.

### Lofts join their sections with the smooth curve

**Limit.** `loft` interpolates across its sections as `interpolate_curve` does. Where the gaps between sections are very uneven the surface can bulge or turn back between two of them, as the curve does between uneven points.

**When it matters.** Lofting a few sections close together and then one far away.

**Options**

1. **Leave it.** Recommended until a caller meets it: a section added in the long gap makes the spacing more even.
2. **A choice in the loft's options** of the local curve that `interpolate_curve_local` gives, at the cost of jumps in curvature at the sections. The sections share one set of parameters, so the quarter would hold for the curve through a point of each section only as far as those parameters come from its own distances. Not tried on a loft.

**Source.** PR #389 (`crates/fit/src/local_interpolation.rs`).

**Update (P4-33).** A turn back can go past the end of a loft. Circles of radius
1 at `z = 0`, 1.01 at `z = 0.001` and 1 at `z = 2` loft to a side whose `z` falls
about 0.0028 below the first section. The radius there is over 1, so the side
passes outside the first cap, and `loft_solid` builds it: a lip that no section
asked for, on a solid that does not cross itself
(`nearly_coincident_sections_fold_the_loft_through_its_cap` in
`crates/kernel/tests/corpus_hard_inputs.rs`). With 0.99 in place of 1.01 the side
passes through the cap, and `loft_solid` refuses it (`CrossesCap`). A ruled loft
does not turn back.

**Later.** Option 2, or another parameterization across the sections, would take
the lip and the crossing away. Both change surfaces that are good today.

### The check of a loft's caps looks at nothing else

**Limit.** `loft_solid` refuses a side that passes through one of its own two
caps (`CrossesCap`), and no other way a body can cross itself: side through side,
and the sides of a swept or a revolved body, are not looked at. A side that,
where it passes through the plane, is outside the outline or no more than the
linear tolerance inside it is kept as touching the edge of the cap. A side that
passes through the plane deeper than that is refused only if it is also more
than the tolerance under the plane and over it there.

A curved outline of radius `r` needs about `sqrt(r / tolerance)` parts of an edge
that runs beside it, and a fixed number are looked at. With the default
tolerance and ruled sides that pass through the plane at 45 degrees to it, a
circle is decided up to a radius of 3000 and is `CapUndecided` from 10 000 when
they pass at the rim or 0.9 tolerances inside it, and from 100 000 when they pass
3 tolerances outside. Those decided take up to 6 seconds optimised. A side that
stays all along within a hundredth of a tolerance of one tolerance inside the
outline can be `CapUndecided` at any size.

**When it matters.** Sections that double back over an end of the loft, and, for
the other operations, any body that folds back on itself.

**Options**

1. **A check that a body does not cross itself,** with phase 5's intersection
   code. Recommended: it covers side through side and the other operations.
2. **The cap check for sweeps and revolutions too,** which have flat caps of the
   same kind. It closes their caps only.
3. **Compare an arc of a side with an arc of the outline by their centres and
   radii,** where both are circles. It takes the limit on large circles away, and
   does nothing for other curves.

**Source.** PR #439 (`crates/kernel/src/cap_crossing.rs`).

### A loft meets its sections but does not keep a rational scale across `v`

**Limit.** `make_compatible` scales every curve so that its end weights are
exactly 1. A surface that was rational across `v` (its weights scale from one
section to the next) is met at its sections but not rebuilt between them: the
loft interpolates the scaled sections.

**When it matters.** Lofting sections cut from a rational surface and expecting
the surface back, rather than the sections.

**Options**

1. **Leave it.** Recommended: it is what `ruled_surface` does, and the end weights must
   be 1 for neighbouring faces to share a boundary bit for bit.
2. **Keep the caller's scale** of each section, which gives up the exact end
   weights.

**Cost.** Option 1 is nothing. Option 2 changes `make_compatible` and every
caller of it.

**Source.** Task P4-13, part b.

### A `Fit` error from a loft does not name the segment or the column

**Limit.** `ConstructError::Fit` wraps the error of `fit` as it is, and it
holds no segment or control point index.

**When it matters.** An interpolation that fails for one column of one segment
of a large loft.

**Options**

1. **Leave it, and refit** the suspect segment on its own, as a loft of one
   segment. Recommended: the shared parameters and knots are checked first, so
   what is left is the interpolation of one column, which a loft of that
   segment alone reproduces.
2. **Wrap the error** with the segment and column, a new variant.

**Cost.** Option 1 is nothing. Option 2 is one variant and a `map_err`.

**Source.** Task P4-13, part b.

### A loft can need a negative control weight where its weights stay positive

**Limit.** Weights of 1000, 1 and 1000 at the middle control point of three even
sections are met by a parabola that is 1 at its lowest, but its middle control
value is -998, and `loft` refuses it with `NonPositiveWeight`, as its contract
says.

**When it matters.** Sections from different sources, with weights far apart.

**Options**

1. **The caller lofts them ruled.** Recommended.
2. **Insert knots across `v`** until the control weights are positive, which
   keeps the surface.

**Cost.** Option 1 is nothing. Option 2 is a step in `fit_loft`
(`crates/construct/src/loft.rs`).

**Source.** P4-33 (`crates/kernel/tests/corpus_hard_inputs.rs`).

### `InvalidDegree` and `NonPositiveWeight` from a split loft do not name the piece

**Limit.** `loft_sections` fits its pieces one after another. `InvalidDegree`
names the failing piece by its section count (`sections`), and
`NonPositiveWeight` names the segment, but neither says which piece it was, so
two pieces of the same size cannot be told apart.

**When it matters.** A loft with several sharp sections and one piece at fault:
the caller has to refit the pieces one by one to find it.

**Options**

1. **Leave it.** Recommended: for `InvalidDegree` the same degree fails every piece
   of that size, and a weight fault is rare.
2. **Add the piece's index** to both variants, or wrap the error with it, which
   is breaking for a `match` that lists every field.

**Cost.** Option 1 is nothing. Option 2 is a field on two variants and a loop
index passed to `fit_piece` in crates/construct/src/loft.rs.

**Source.** Task P4-14, part 1.

### A `Loft` does not record which input sections it spans

**Limit.** The pieces of `loft_sections` come back in order, and each holds its
own sections, but nothing says which indices of the input row the first and the
last of a piece are.

**When it matters.** A caller that matches pieces back to its own sections after
several sharp sections, without recomputing the split from the flags.

**Options**

1. **Leave it.** Recommended: the split follows from the flags, which the caller
   holds: the pieces run between the sharp inner sections.
2. **Add a field** to `Loft`, `first_section: usize`, which `loft` would set to 0.

**Cost.** Option 1 is nothing. Option 2 is one field, breaking for anyone who
builds a `Loft` by hand.

**Source.** Task P4-14, part 1.

### Every piece of a split loft carries the knots of the other pieces

**Limit.** The curves of each segment are made compatible once across all
sections, so that a sharp section is one curve for both neighbours. Each piece's
`u` knot vector is then the union of the knots of every section, including those
it does not pass through, and its surface has control points a lone piece would
not need.

**When it matters.** A loft whose pieces have very different curves (a circle in
one, a spline with many knots in another): the simple piece is as large as the
complex one.

**Options**

1. **Leave it.** Recommended: sharing the boundary bit for bit needs one knot
   vector at each sharp section, and the surplus knots do not change the shape.
2. **Remove the surplus knots** from each piece after fitting, with `nurbs`
   knot removal, which would have to leave the shared row's knots equal on both
   sides. That is a bound to check and a second knot vector to reconcile.

**Cost.** Option 1 is nothing. Option 2 is a pass after `fit_piece`, and it
loses the bit-for-bit equality of the shared row unless both sides are
reduced together.

**Source.** Task P4-14, part 1.

### A layered ring that stays at one point is refused only at a solid's cap

**Limit.** `build_layered` takes a ring whose edges all stay at one point, such
as a `NurbsCurve` with equal control points. `Body::validate` refuses it only at
the start or end of a solid, where the cap has no area (`Fault::LoopTooThin`).
Everywhere else it passes `validate` and `validate_geometry`:

- **Between two layers, in a solid as in a sheet.** Two cones tip to tip pass as
  one solid, pinched to a point in the middle, and its volume is that of both.
- **At either end of a sheet**, where a cone's apex should be.

The loop of each side there is still a rectangle in (u, v), so nothing shows
that its edge has no length.

**When it matters.** For a caller of `build_layered` whose rings shrink to a
point, closed solids included. `loft_solid` and `loft_sheet` take a point as a
`LoftSection::point` at an end, and refuse a section of splines that stays at one
point, as option 1 says, with `LoftError::ShortSegment`. Revolved bodies with
spline sides and poles are P4-26, which builds them for full and part turns. A valid result of `build_layered` does not show that no
inner section was a point. `Circle` and `Line` refuse to be that small, so it takes
a spline.

**Options**

1. **Each caller refuses a ring at one point by name**, inner rings as well as
   the ends. Recommended: it knows its tolerance, which the builder is not
   given. A section given as a point is known already: `loft_sections` refuses
   an inner one (`InnerPointSection`), and `LoftPiece::collapsed` tells of one at
   an end. Neither sees a curve section that is a point in disguise (the next
   entry), whose control points the caller has to compare.
2. **The geometric check refuses an edge that stays within the tolerance of one
   point.** It finds one in any body, but the check samples edges, so it needs a
   rule for a short edge between its samples.

**Cost.** Option 1 is a comparison in each operation. Option 2 is one more pass
in `crates/topology/src/geometric.rs`, with its boundary tests.

**Source.** P4-21, the PR that adds rings of one and two edges
(`a_ring_that_stays_at_one_point_passes_inside_a_solid` and
`a_ring_that_stays_at_one_point_is_refused_only_at_a_cap` in
`crates/kernel/tests/layered_small.rs`).

### A curve section that is a point in disguise is not seen as collapsed

**Limit.** Only `LoftSection::point` gives a collapsed end. A curve section whose
control points all lie within the linear tolerance of one point is lofted as a
curve: `Loft::collapsed` is false for it, its net row is not one point, and the
neighbouring distance may be small enough to be refused as `SectionsTooClose` or
fitted with a surface that has a near-zero width at that end.

**When it matters.** A caller that builds a section from a profile that shrinks
to nothing (a circle of radius 0, a curve produced by an earlier operation) and
passes it as a curve.

**Options**

1. **Leave it.** Recommended: design.md asks for degenerate ends to be marked,
   not found by chance, and `LoftSection::point` is the mark.
2. **Detect it** in `loft_sections` and treat the section as a point. That would
   give two ways to say the same thing and a tolerance to choose.

**Cost.** Option 1 is nothing. Option 2 is a check of every curve section's
control points in `loft_sections` in crates/construct/src/loft.rs, and a rule
for which point it collapses to.

**Source.** Task P4-14, part 2.

### `make_compatible` errors from a loft count curve sections, not the whole row

**Limit.** After a first point section, the `index` in an error from
`make_compatible` that `loft_sections` returns is the position among the curve
sections, one less than the section's index in the row, while the joint,
closure and distance errors use the index in the row.

**When it matters.** A caller that has a point first and gets a compatibility
error: the index names the section before the one at fault.

**Options**

1. **Map the index** in `loft_sections` with one `map_err`. Recommended: every
   loft error would then name a section the same way.
2. **Leave it**, as usage.md and the `loft_sections` docs say now.

**Cost.** Option 1 is one `map_err` in crates/construct/src/loft.rs, and it
changes the number a caller sees after a first point. Option 2 is nothing.

**Source.** Task P4-14, part 2.

### Splitting sections: the length of a piece is a chord sum, and the points are not proposed

**Limit.** `split_sections_at` measures a piece by the sum of the straight
distances between the ends of its parts (one part per segment it covers, cut
parts included). That is a lower bound of the arc length. A piece that is a whole
closed segment, such as a circle cut at one point, has chord 0 and is refused as
`PieceTooShort`, though it is long. A long arc whose ends are close is judged by
its chord too. Closed sections also come back starting at the first point, not at
the old start, and no helper proposes the points (a later task).

**When it matters.** A closed section of one segment cut at one point, which is a
way to move a start (`with_start` does that); and any piece that bends back on
itself within the linear tolerance.

**Options**

1. **Measure each part at its middle as well**, two chords per part. Recommended:
   a whole circle then has length twice its diameter, and straight pieces are
   unchanged except for a rounding in the middle point.
2. **Use the arc length** of the part, by quadrature. Exact, but rounds at the
   boundary the tests pin, and costs an evaluation rule.
3. **Leave it**, as now.

**Cost.** Option 1 is a few lines in `crates/construct/src/sections/split.rs`
(`Splitter::split`); it changes which pieces are refused only for closed parts.

**Source.** Task P4-12.

### A short tangent is checked at the given vectors, not along the field

**Limit.** `loft_with_ends` refuses a first-derivative vector shorter than the
linear tolerance, but the field `D(t)` between the vectors is a blend of them
and can pass through zero between two opposite ones. There the surface has no
normal, and no error is given.

**When it matters.** Tangent vectors that change direction along a section,
which a neighbouring surface does not give but hand-made vectors might.

**Options**

1. **Leave it.** Recommended: the vectors a neighbouring surface gives do not
   flip, and a sampled check needs a sampling rule chosen for it.
2. **Check the field** at the Greville sites of the compatible curve, or find
   the minimum of its length by root finding, and refuse a length under the
   tolerance.

**Cost.** Option 1 is nothing. Option 2 is one function in
`crates/construct/src/loft_ends.rs` and either a new error or wider use of
`ZeroTangent`.

**Source.** Task P4-15, part a.

### End derivatives at a point end and at sharp sections

**Limit.** `loft_with_ends` prescribes derivatives at the outer ends of a loft
only. A point end (P4-14) refuses them (`EndOnPoint`), and the sharp sections
between pieces are plain creases: the derivatives cannot be set on either side
of one, for example to make two pieces meet a neighbour smoothly there.

**When it matters.** A cap that closes to a point with a tangent condition, or
a crease that must still follow a neighbouring surface at its own section.

**Options**

1. **Leave it.** Recommended until a caller needs it: the outer ends are the
   ones a loft meets a neighbour at, and a piece can be lofted on its own.
2. **A point end takes the tangent of the neighbouring row**, so a cone's apex
   gets a direction; this needs a rule for the collapsed row's vectors.
3. **Per-section conditions** on `LoftSection`, with each piece taking those at
   its two sections: a larger change to `LoftSection` and to the degree rule.

**Cost.** Option 1 is nothing. Option 2 is a rule and a changed error in
`crates/construct/src/loft_ends.rs`; option 3 touches `loft.rs` and `LoftEnds`.

**Source.** Task P4-15, part a.

### A lofted body takes no end derivatives

**Limit.** `loft_with_ends` gives surfaces that meet a neighbour with G1 or G2,
but `loft_solid` and `loft_sheet` take no `LoftEnds`, so they build no body from
such a loft.

**When it matters.** A lofted body that must blend into a face.

**Options**

1. **A `LoftEnds` in `LoftBodyOptions`.** Recommended: the struct is
   `#[non_exhaustive]`, so adding a field breaks nobody.
2. **The caller builds the body** from the surfaces with `build_layered`.

**Cost.** Option 1 is a field, a setter and one call in
`crates/kernel/src/loft.rs`, with tests.

**Source.** P4-33.

### The degree of a piece counts only its own end derivatives

**Limit.** In a split loft each piece has its own degree, and the derivatives
at an outer end raise only the piece they touch (a two-section first piece with
a tangent has degree 2 while the rest keep theirs). A caller who wants one
degree throughout must give it, and each piece must then have enough sections
and derivatives (`InvalidDegree` names the piece's section count).

**When it matters.** A loft whose first piece is short, with a degree given
above its section count minus one.

**Options**

1. **Leave it.** Recommended: it follows from the per-piece fit of
   `loft_sections`.
2. **Raise every piece to one degree** by adding conditions to the short ones;
   there is no condition to add without changing the surface.

**Cost.** Option 1 is nothing. Option 2 is a change to the fit of each piece.

**Source.** Task P4-15, part a.

### The size of `across` shapes a loft that continues a neighbour

**Limit.** `across` sets the length of the tangent carried over, and with it the
whole loft, with nothing to say what length fits. In the validation case of
P4-33, a loft from a circle of radius 2 through a section at height 1.5 to a
point at 3 stays below the point with `across` 1, and with 0.5 rises 0.14 past
it and comes back down. Both meet the neighbour with G2.

**When it matters.** A loft with end derivatives whose `across` is far from the
ratio of the two surfaces' speeds.

**Options**

1. **Say in the documentation to match the speeds:** `across` about the loft's
   length over the neighbour's length per unit of its parameter. Recommended.
2. **An option that scales `across` from the two lengths.**

**Cost.** Option 1 is a paragraph in docs/usage.md. Option 2 is a setter on
`EndSurfaceOptions`, which is `#[non_exhaustive]`.

**Source.** P4-33 (`with_a_short_tangent_the_loft_rises_past_its_apex` in
`crates/kernel/tests/validation_case.rs`).

### End derivatives from a neighbour are exact only in the section's space

**Limit.** `end_derivatives_from_surface` takes the neighbour's `D1` and `D2` at
the Greville sites of each segment and solves one square system, so the field
the loft is given equals `D` at the sites. Where `W D` lies in the section's
space (a sphere through a circle, a cylinder, a plane, or a neighbour whose
`v` partial is in the same spline space) it equals `D` everywhere. Elsewhere
the loft meets the neighbour in position at the sites and is close in normal
and curvature between them. Measured (task 29 and P4-6, 192 samples, a
bicubic neighbour whose `v` partial has two more knot rounds than the
section, the loft going 1.5 away across `v`, `across = (0, 0.5)`):

| end | section | angle (rad) | curvature mismatch (1/mm) |
|---|---|---|---|
| `First` | coarse, 6 control points | 5.9e-2 | 4.2 |
| `First` | refined once, 9 | 2.1e-2 | 2.2 |
| `First` | refined twice, 15 (the neighbour's space) | 3.2e-16 | 3.3e-14 |
| `Last` | coarse, 6 | 2.1e-1 | 25.6 |
| `Last` | refined once, 9 | 3.2e-2 | 4.0 |
| `Last` | refined twice, 15 (the neighbour's space) | 6.3e-16 | 1.0e-13 |

The gap stays under 1e-15 in all rows. The sphere and cylinder cases are
under the bounds of part a's `angle_bound` and `curvature_bound`. These are
measurements of one neighbour; they are not a bound, and none is stated in
design.md until the owner chooses one.

**When it matters.** A section coarser than the neighbour's own parameter
lines, with a curvature condition.

**Options**

1. **Leave it, and refine the section** to the neighbour's knots first (the
   rows above show the mismatch falls to rounding). Recommended: nothing to
   decide until a bound is wanted.
2. **Fit more samples by least squares** in the helper: also exact in the
   section's space and smaller between sites, but it needs a rule for the
   sample count.
3. **Check the mismatch** after the loft and refuse a loft over a given bound.

**Cost.** Option 1 is nothing. Option 2 is a second solve in
`crates/construct/src/loft_neighbour.rs`, same signature.

**Source.** Task P4-15, part b.

### The end-derivative helper does not refuse an `across` along the section

**Limit.** `end_derivatives_from_surface` takes `across` as a fixed `(du, dv)`
and does not check that it crosses the section. An `across` along the section
gives vectors tangent to it, and the loft has no surface there.

**When it matters.** A caller who gets the direction wrong; `loft_with_ends`
will then fail at a section's tangent only if the vector is short.

**Options**

1. **Leave it.** Recommended: the section's path is a `Curve2` and the check
   needs its direction at every site against `across`, a rule to choose.
2. **Refuse an `across` whose cross product with the path's tangent is under
   a tolerance** at any site: a new error name.

**Cost.** Option 2 is one check in `crates/construct/src/loft_neighbour.rs` and
one `ConstructError` variant.

**Source.** Task P4-15, part b.

## A sphere of large radius fails `check_surface` at its pole

**What.** `shape_checks::check_surface` demands a normal wherever `|S_u x S_v| > 1e-12`. On a sphere that is `R^2 cos(v)`, which at a pole is `R^2 * 6.1e-17` because `cos(pi/2)` is not 0 in `f64`: above `1e-12` once `R` is above about 128. A sphere of that size that follows its own rule (no normal where `R cos(v)` is at most the tolerance) is reported as a failure.

**When it matters.** Running `check_surface` on a sphere with a pole in its domain and a radius over about 128 mm. The tests of `Sphere` use sizes that avoid it.

**Options**
1. **Add `check_surface_with_band`,** which takes the tolerance and accepts `UndefinedNormal` within it, leaving `check_surface` as it is. Recommended; no existing assertion is weakened.
2. **Raise the `1e-12` threshold for every surface.** Weakens the check for all shapes.
3. **Leave it** and keep poles out of large test spheres.

**Cost.** Small for option 1, in crates/shape-checks.

**Source.** G6 part 1 (PR #246).

## No `test-bodies` builder for a frustum, a sphere or a torus

**What.** S2 says G5, G6 and G7 add a frustum, a sphere and a torus to the `test-bodies` crate. None of the three has a builder there. The whole-sphere body is built in the tests of `topology` (`crates/topology/tests/collapsed_bodies.rs`).

**When it matters.** A test outside `topology` that needs a body on a cone, sphere or torus has to build it by hand.

**Options**
1. **Add the three builders when a test outside `topology` needs one.** Recommended; the builders then have a user to check them.
2. **Add them now,** with no new test using them.

**Cost.** One module each in crates/test-bodies, reusing the `topology` helpers.

**Source.** G6 part 2.


## Area error is an estimate, and surface breaks inside a p-curve can be missed

**What.** The error of `face_area`, and of `face_volume`, is the change between a Gauss-Legendre rule and one of twice the points, plus a bound on rounding. It is exact for polynomial integrands, and for others it is an estimate, not a proof. The bound on rounding does not cover `evaluate` and `derivatives` being a few ulps off: on an area of 0.032 the result was off by 3.8e-16 with an error of 1.9e-16.

The surface's `u` and `v` breaks are found along each p-curve in 16 equal steps: at the end of a step that is exactly on the break, by bisection in a step whose ends are on opposite sides of it, and on both sides of a turn inside a step, where the coordinate goes back past the break. A turn is looked for where the derivative has different signs at the ends of the step, or is zero at one of them, but not where it is zero at both. A `NurbsCurve2` is also searched for its crossings from its control points, which finds every change of sides however often it turns (crates/topology/src/spline_crossings.rs), except between crossings that are closer than rounding tells apart. So a crossing can be missed only where the p-curve turns twice within one step, or once in a step that is level at both ends, and is either of a type from outside the kernel, or a spline with a piece between two knots that cannot be cut out of it, for weights too far apart. The error may not show it: the first counts of points can agree with each other and all miss the part between.

A p-curve that lies along a break, but that rounding puts now on one side of it and now on the other, is cut at most of the 16 steps. The result is right, and costs more. The cost can grow with the knots of the p-curve, since each piece between two of them has 16 steps of its own to be cut in. Measured for the area of a face, at targets of 1e-3 to 1e-12 with at most 128 points: spline p-curves of degree 2, 3 and 5 along a break at `u` = 0.1, 0.3 or 0.7, with 0 to 16 interior knots, equally or unevenly spaced, took 0.5 to 12.4 times the evaluations of the surface that they took before p-curves were split at `u` breaks. That is the range measured, not a limit. A straight p-curve at constant `u` is exact and is not cut.

A slanted side is cut at each `u` and each `v` break it crosses, so its cost grows with the breaks and depends on the shape of the face. The figures here are for the area of the faces named, at most 128 points and a unit square domain with equally spaced breaks. They are not limits.

- With 15 breaks each way and a target of 1e-3, 200 random triangles and quads with corners 0.25 to 0.49 from the middle of the domain took 1.3 to 3.2 times the evaluations they took before.
- In the same setting the strip (0, 0), (1, 0.03), (1, 0.06), (0, 0.03) took 8.5 times and the sliver (0, 0), (1, 0.03), (0, 0.01) 15 times. Their long sides cross every `u` break and no `v` break.
- At tighter targets most faces cost less than before, since uncut sides needed far more points. With 1 to 15 breaks each way, 40 of the triangles and quads took 0.005 to 8.9 times at 1e-6. At 1e-9 they took 0.005 to 0.63 times, and nearly all missed that target before. Where the uncut sides met the target with few points, the cost is higher there too: on a flat surface of degree 1 the strip took 8.5 times at 1e-9 as well, since the bends of its two long sides cancel.

The same can happen with no break at all, on a spline whose weights are far apart: most of the change is then in a very short part of `v`, and the first counts of points all miss it. Measured on a full turn, about the y axis, of the line from (0, 0) to (3, 0) and the cubic with control points (3, 0), (3, 1), (1, 2), (0, 2) and weights 1, w, w, 1, with a target of 1e-2:

- For w = 1e3 and 1e4 the volume was right within its error.
- For w = 2e4, with a target of 0.05, it was returned as `Ok` with 20.996 and an error of 0.039, where 41.881 is right. At a target of 1e-2 that is `ErrorNotReached` with the same two figures.
- For w = 3e4, with a target of 0.05, it was returned as `Ok` with 20.979 and an error of 0.026, where 41.883 is right.
- From w = 4e4 `revolve_solid` refuses the profile with `RevolveError::Invalid` and `ShellUndecided`, since `validate_geometry` cannot tell that the body is the right way out.

A small body needs no such weights. The first counts of points already meet the default target of 1e-6 there, and the estimate is at its weakest with so few. Measured for the area of the same full turn at a thousandth of the size, with control points (0.003, 0), (0.001, 0.002), (0.003, 0.002), (0, 0.002) and weights 1, 0.3, 10, 1: it was returned as `Ok` with 9.1180e-5 and an error of 6.2e-8, where 8.9573e-5 is right. A target of 1e-10 gave the right area. Of 1077 outlines of that size, with other inner control points and weights from 0.1 to 10, 26 had an area farther off than its error, and of 371 at a fiftieth of the size 1 had.

**When it matters.** A p-curve type from outside the kernel, or a spline with weights too far apart to be cut, that turns as above beside a break, or an integrand with a sharp feature that two successive counts of points agree on by chance, such as weights 2e4 apart, or a body so small that the default target is loose for it: pass a target that fits its size. The cost matters for many faces split along knot lines with spline p-curves, and for long thin faces that slant across many breaks.

**Options**
1. **Keep the estimate and document it.** Recommended until a real face has one of these cases.
2. **A method on `Curve2` that gives where a coordinate crosses a value,** so that a type from outside the kernel can answer as a spline does. A public trait changes.
3. **Add a derivative-based bound per piece,** as S8b does for rational pieces. Rigorous, but needs bounds on the derivatives of every surface. The only one of these that finds the case of weights far apart.
4. **Split p-curves at the knots the surface's own curves give,** in the surface's `u_breaks` and `v_breaks`, with exact crossings from the intersection phase.
5. **Do not cut a step whose ends are both within a few roundings of the break,** for the cost alone. Needs a bound on the rounding of `evaluate`, which grows with the degree of the p-curve.

**Cost.** Option 2 is a new method on `geometry::Curve2`. Option 3 is a bound on `|S_u x S_v|` derivatives for each surface type; option 4 waits for phase 5. Option 5 is one comparison in `crossings`.

**Source.** M1 part 1 (area), PR #249. Also volume (M1 part 2, PR #263). A `v` break exactly at the end of a step was fixed in PR #373. `u` breaks were added in PR #377 (crates/topology/tests/area_u_breaks.rs), which measured the cost. A turn inside a step was fixed in PR #378 (crates/topology/tests/area_break_turns.rs), which measured the cubic and the quartic. Turns that the steps do not see were fixed for splines in task M1. Weights far apart and small bodies were found with P4-26, part 1.


## The default target of a measure is absolute, so a large body misses it

**Limit.** `MeasureOptions::default` asks for an error of 1e-6 in the unit measured, whatever the size of the body. The error includes a bound on rounding that grows with the value, so a large body cannot meet it: `volume` returns `ErrorNotReached` with a value that is right to about 1e-15 of itself. Plain `test_bodies` primitives with a corner or the centre of the base on the origin show it. A cube and a cylinder of equal diameter and height, both axis aligned, met the target at a size of 500 mm (volumes of about 1e8 mm3) and missed it at 700 mm (about 3e8). Tilted, they missed it at 500 mm. `Body::area` misses its default target too, for a cube or cylinder 10 m in size, and meets it at 3 m.

**When it matters.** Any caller with default options and a body of about 1e8 mm3 or more, a part half a metre across. Until then, pass a target that fits the size, for example `MeasureOptions::default().with_error(1e-9 * size.powi(3))`, or read the value from `ErrorNotReached`.

**Options**
1. **A relative target beside the absolute one,** as a new setter of `MeasureOptions`, met if either is. Recommended: `MeasureOptions` is `#[non_exhaustive]`, so it breaks nobody.
2. **Make the default target relative.** It changes what the default returns.
3. **Leave it, and say so in the docs.**

**Cost.** Option 1 is a setter, a getter and the comparison in `crates/topology/src/measure.rs`, and needs a public name.

**Source.** The stress test of the public boolean, on commit 4660fbb5.


## Volume far from the origin loses accuracy, and the evaluation bound is not certified

**Limit.** `volume`, `shell_volume` and `face_volume` integrate `S · (S_u x S_v) / 3` about the origin of the model, so the terms are the size of the body's distance from it and so is the rounding bound: a tetrahedron 1000 mm out cannot reach a target of 1e-9 mm3. The error also has a term of 8 roundings of `|S| |n|` for evaluating the surface; the 8 is the author's own, not certified, and a spline of high degree needs more (Higham's gamma_n grows with the number of operations, and the de Casteljau and de Boor evaluations with the degree).

The cancellation is in the absolute error, so it hurts a small body most. The integer tetrahedron with corners (419, 764, -88), (451, 838, -79), (422, 763, -71), (422, 765, -75) has a volume of exactly 3 mm3, but its faces contribute about ±2e4 mm3 each, and their best errors are 7.7e-10, 1.1e-9, 3.4e-11 and 6.9e-10 mm3, about 2.6e-9 in all. A target of 1e-9 mm3 fails with `ErrorNotReached`, whose best measure is 3.000000000015 with an error of 2.6e-9; a target of 3e-9 fails too, since two faces miss their share of 7.5e-10, though the sum is under it. More points do not help, since the rounding bound grows with them.

**When it matters.** A body far from the origin with a tight target, above all a small one whose volume is far below its faces' terms, and a high-degree spline face.

**Options**
1. **A reference point in `MeasureOptions`, used by faces, shells and the body alike,** so the target is still shared equally and the volume is the same. A caller would pass a point near the body, such as the centre of its bounding box. Recommended.
2. **Measure each shell and body about its own bounding-box centre without being asked.** Gives the accuracy with no change for callers, but `face_volume` is documented as about the origin of the model, and a shell's target would no longer be the sum of its faces' (PR #263 tried a per-shell point and rejected it for that).
3. **A degree-dependent rounding bound for evaluating splines,** from a published analysis, in place of the 8.
4. **Leave it as it is.**

**Cost.** Option 1 is a setter and a getter on `MeasureOptions`, which is `#[non_exhaustive]`, so it breaks nobody. Option 2 changes what `face_volume` returns. Option 3 needs the degree from `Surface`.

**Source.** M1 part 2 (volume), PR #263. The small-body case from the release-4 stress run, PR #271.

**Update (S9).** `Body::signed_shell_volume` measures about a vertex of the shell, so the terms are the size of the shell. It has no target to share, so option 2's objection does not apply to it. What is left is the rounding of the surface's own points, which goes with the shell's distance from the origin and its length. Blocks, from a wide plate to a needle, are undecided when they are thinner than 2 to 64 roundings (`2^-53`) of the two added up: at most 7e-12 mm at 1 m and 7e-9 mm at 1 km. Solids between two bicubic patches need up to 260 of them. One kind of face needs more. If the lines of constant `u` and those of constant `v` both run nearly along a long thin face, its two derivatives are nearly parallel, and their cross product loses most of its digits. In needles whose height leans along them by half their length, that began at about 2e-9 of the length: at the default tolerance, a needle 1e-5 mm thick and over 5 m long. The more they lean, the sooner. `volume`, `shell_volume` and `face_volume` are as they were.

**Update (P4-25).** The blocks above do not stand for thin rings and part turns with a large radius that are far from the origin: these are undecided much sooner. Measured with `revolve_solid` at the default tolerance, about an axis through the origin, by a full turn and by 6.2 radians, which gave the same verdicts. Sections are radial width by height, in mm. Refused at radius 1 m and 10 m up the axis: 0.0001 x 0.00003 and 0.00003 x 0.0001 (for the first, a volume of 1.9e-5 mm3 with an error of 4.7e-5). Refused at radius 10 m and 1 m up: the same two. Refused at radius 10 m and 10 m up: those two, 0.0001 x 0.0001, 0.001 x 0.00003 and 0.00003 x 0.001. None of these five sections was refused at radius 1 or 100 mm up to 10 m up the axis, at radius 1 m up to 1 m up, or at radius 10 m at the origin. The cause has not been established. **When it matters:** for a very thin washer or shim of a large radius, placed far from the origin. **Options:** find which term of the error grows, and tighten it (recommended); or leave it, since the refusal is safe and the caller can build nearer to the origin. **Source.** P4-25.

**Update (P4-27 part 1).** `volume` can be off by far more than the error it reports for a small revolved body far from the origin whose axis is a little out of the profile's plane, or leans across it, by less than the linear tolerance. The body is valid, but its cones and cylinders miss the caps by up to that much, and the gap counts times the distance from the origin. Measured at (1000, 1000, 1000) mm with an axis 2e-6 mm out of the plane at one end and 2e-6 mm the other way at the other, turned 4 radians: a section about 1 mm across was 1.2e-3 mm3 off with walls (0.07 %) and 6.6e-4 with slanted sides. One about 0.1 mm across was 6.6 % and 5.2 % off. The reported errors were 3e-8 mm3 or less. By a full turn the largest was 1.2e-5 of the volume, and at the origin none was over 4e-10 of it. This is new with cones: before, such a leaning wall or slanted line was refused, and given as a spline of degree 1 it has a side that meets the caps, which was within 7e-9 of the volume. **When it matters:** for parts of about 1 mm or less, 1 m or more from the origin. **Options:** option 1 above, a reference point near the body (recommended), or build near the origin and measure before moving. **Source.** P4-27 part 1.

**Update (P4-27 part 2).** Spheres and tori have the same limit. For a very small body the error can be larger than the volume, which can then have the wrong sign: a ball of radius 0.01 mm at (1000, 1000, 1000) mm, turned 4 radians, has 2.7e-6 mm3, and with the axis 6e-6 mm out of the plane gave 7.2e-5 mm3 to one side and -6.7e-5 to the other, with a reported error of 9e-12. By a part turn an axis that is only shifted out of the profile's plane, and does not lean, shows it too, for every section but one of lines along the axis and square to it that is clear of the axis. For that section only a leaning axis can. Measured on sections about 1 mm across, built at (1000, 1000, 1000) mm about a tilted axis against the same at the origin, turned 4 radians, about one direction of the axis. With the axis shifted by 2e-6 mm: under 1e-11 of the volume for a square ring clear of the axis, 5.5e-7 for slanted sides clear of it, 9.3e-6 for a whole tube, 2.2e-6 for half a tube, 6.6e-5 for half a ball, and 5.6e-5 for a square with a side on the axis, whose sides are planes and a cylinder, so that this is not new with cones. It grows with the shift, 2.6e-4 for half a ball at 8e-6 mm, and depends strongly on the direction of the axis. Over 200 random directions at a shift of 2e-6 mm it was up to about 0.5 % for half a ball 1 mm across (median 0.24 %) and 0.12 % for one 2 mm across, and at 8e-6 mm up to 2 % for the smaller one. With the axis not shifted, all sections about that first direction were under 2e-11, and by a full turn all of them were within the reported error. Over the 200 directions half a ball 1 mm across was up to 6.4e-10 off with no shift, and by a full turn 16 of the 200 were outside the reported error, the worst listed 7.0e-9 mm3 off against 1.3e-9 (about 3e-8 of the volume). The reported errors by a part turn were 4e-7 mm3 or less. **When it matters** and **options** as above. **Source.** P4-27 part 2.

**Update (M1).** Option 2 was looked at again, for the slivers between p-curves that are off their edges. It cannot be had without changing an expected value: `a_shells_target_is_shared_equally_between_its_faces` and the tests of a whole that misses its target, in crates/topology/tests/volume.rs, take a shell's value and error to be exactly the sum of its faces'.


## Slack p-curves can turn the sign of a thin ring

**Limit.** `signed_shell_volume` and check 7 of `validate_geometry` integrate over each face as its p-curves bound it. A p-curve may be off its edge by just less than the edge's tolerance, so faces that meet at an edge need not quite meet in space. The error has no term for that.

A convex shell keeps its sign whatever the slack. The volume is measured about one of its vertices, which is on the inner side of every face, so each face adds its area times a distance that is never negative, and `validate` has already seen that its area has the right sign. On a shell with a hole or a bend, some faces look towards that vertex and the parts cancel. Take a flat ring of radius `R`, width `w` and thickness `t`, with its outer wall drawn `s` too short at the top and at the bottom and its inner wall as much too tall. The volume comes out short by `8 / 3 pi s R^2` of `2 pi R w t`, and so negative for `t` under `4 / 3 s R / w`. That is worked out, not met on a body.

**When it matters.** For a thin ring or a thin tube whose p-curves are all off the same way by about the tolerance. At the default tolerance, a ring of radius 100 mm and width 1 mm would have to be thinner than about 0.0013 mm. The bodies that the kernel builds have p-curves off by rounding only. Edges that phase 5 fits will not.

**Options**

1. **Add what is between each p-curve and its edge.** The strip between the two is a row of thin quadrilaterals between the samples that check 4 already takes, and closes the shell. Its part of the volume can be added, or its size added to the error. Recommended once a boolean gives fitted edges (P5-30).
2. **A term in the error of every measure,** as option 2 of "The error of a measure does not cover p-curves that are off their edges". That is a decision about all public measures.
3. **Leave it.**

**Cost.** Option 1 is a sum over the halfedges of a shell in crates/topology/src/measure.rs, with no change to the API.

**Source.** S9. `slack_p_curves_do_not_turn_a_plate_inside_out` in crates/topology/tests/right_way_out_boundaries.rs has the convex case.


## A good solid can be undecided if a spline has weights far apart

**Limit.** A rational piece with weights far apart runs most of its way within a small part of its parameters, beside an end: with weights 1, `W`, 1 it is about `1 / W` of them. Two counts of points that both step over that part agree on a volume that is wrong. `signed_shell_volume` finds that they did, in two ways. Each face together with the cone over its loops bounds a solid, so the moments of the two (the integrals of `x n`, `y n` and `z n`) show how far they are from closing up. And the steps along each piece of a loop have to add up to the way from its start to its end. Both are taken in a box turned to fit the shell, in units of its sides. What is missing goes into the error, and points are added, up to 128 a piece.

That is not always enough, and then a good solid is `ShellUndecided`: `validate_geometry` refuses it, and so does `extrude_solid`, which built it before S9. How far apart the weights can be depends on the shape. Random solids, with the weights up to so many times apart:

| Solids | None was undecided up to | Undecided above that |
|---|---|---|
| Extruded from two Bézier curves of degree 2 to 6: about as wide as high, thin and sheared, or tall | 2000 | 14 to 18 of 100 at 5000 |
| Between two patches of degree 2 to 6, also stretched | 300 | 1 or 2 of 60 at 1000, about a twelfth at 3000 and a fifth at 10,000 |
| Extruded, 100 times as long as wide | 300 | 12 of 60 at 1000 |
| 1000 times as long as wide | 100 | 8 of 60 at 300, 43 at 1000 |
| 10,000 times | 100 | 30 of 60 at 300 |
| 100,000 times | 30 | 11 of 60 at 100, 40 at 300 |

In the last four the long thin base lies turned in the (u, v) of its plane. The lines of constant `v` that the face is integrated along then run far outside it, and the parts outside cancel, but not what the points miss of them. It also takes longer: 11 ms for a spline face with weights of 300, where one with equal weights takes 0.4 ms.

Both ways are estimates, not proofs. A piece that leaves and comes back to the same place, all within the part that the points step over, would hide what it goes round. Of about 15,000 random solids with such splines, with weights up to 1e12 and from a cube to a needle 1e9 times as long as thick, whose volume was worked out by a rule that sees the ends, none got the wrong sign, and no volume found was off by more than its error. Among undecided results a searched-for case can be off by more than its error estimate: hill climbing at weights up to 1e6 reached a value of -0.0155 with an error of 0.517 where the true volume is 1.261, and it is reported as `ErrorNotReached`, so no wrong sign comes out.

**When it matters.** For a spline with extreme weights, from a file or a fit. The weights of a conic arc of up to a half turn in two pieces are between 0.7 and 1.

**Options**

1. **Points that crowd towards the ends of a piece,** at even steps of `ln(t / (1 - t))` (the tanh rule), from 32 points on. Tried on random solids like these: all were decided, between patches with weights up to 1e6 and extruded with weights up to 1e4, in less than half the time. But it failed on thin domes of degree 16 and more with equal weights, where Gauss points do well, so it needs a rule for when to use which. Recommended.
2. **On a plane, integrate along the short way of each loop.** The integrand there does not depend on the direction in (u, v), so the lines can run across a long thin face instead of along `u`. That is for the last four rows of the table, and can go with option 1.
3. **More than 128 points.** Each doubling reaches weights about four times as far apart and can take four times as long.
4. **Leave it.**

**Cost.** Options 1 and 2 are in crates/topology/src/measure.rs, with no change to the API. Option 2 would also change the values of the public measures in their last digits, unless it is kept to the sign.

**Source.** S9 and its reviews. crates/topology/tests/right_way_out_weights.rs has the cases.


**Update (P4-33).** A lofted prism 1 mm high, of a conic over a chord of 2 mm
with a middle weight of 1e4 or 1e6 (1e3 is built), is one: `loft_solid` refuses it with
`ShellUndecided` (`a_conic_with_a_weight_far_from_its_ends` in
`crates/kernel/tests/corpus_hard_inputs.rs`).

## Volume, area and a profile's area can be wrong if a spline has weights far apart

**Limit.** `volume`, `shell_volume`, `face_volume` and the three for the area take the error of their quadrature from the change between two counts of points. On a rational piece with weights far apart both can step over the part beside an end where it runs most of its way (see the entry above), and agree. The result is then `Ok`, with a small error, and wrong. Forty random solids over the unit square, under one patch whose inner weights are all `W` and the others 1, with at most 128 points:

| `W` | Target | `Ok` | of these, off by over a tenth |
|---|---|---|---|
| 100 | 1e-6 mm3 | 13 | 0 |
| 1e4 | 1e-6 mm3 | 0 | |
| 1e6 | 1e-6 mm3 | 13 | 13 |
| 1e10 | 1e-6 mm3 | 40 | 40 |
| 1e4 | 1e-3 mm3 | 8 | 8 |
| 1e6 | 1e-3 mm3 | 40 | 40 |

`Profile::new` has it too, sooner. It takes the area of a loop from 16 points in each span, with no error. That area was off by more than a fifth for most random profiles with weights of 300. The profile with a peak in `a_solid_with_strongly_weighted_sides_is_never_called_inside_out`, at a weight of 1e6, is refused with `AreaTooSmall`.

**When it matters.** For a spline with extreme weights, as above, and sooner the larger the target.

**Options**

1. **Give the error of a volume the two parts that `signed_shell_volume` has.** They hold for each face by itself, about any point. The integral of `|S_u x S_v|` has no such check, but that of `S_u x S_v` over the same points does: it is half of that of `p x dp` round the loops. Recommended. The errors that these functions return would change, so it is a decision for the owner.
2. **Take a profile's area from `NurbsCurve2::chord_area`,** whose bound on its error holds for any weights that it accepts. Recommended for `Profile::new`, whatever is done for the rest.
3. **Document it.**

**Cost.** Option 1 is in crates/topology/src/measure.rs, for a fifth to two fifths more time on small faces and next to none on large splines. Option 2 is in crates/construct/src/profile.rs.

**Source.** Found in the review of S9; there before it.


## The sign of a shell's volume costs more on splines with many knots

**What.** Check 7 of `validate_geometry` looks at each surface in a grid of points for each side of each face: 4 by 4 and 8 by 8 for each smooth piece of a side and each `u` interval of the surface between two breaks. It also looks at 8 points along each of those pieces. So on a spline with knots in both directions the time goes with the number of cells between them in (u, v), about 0.08 ms for each when there are many. Nothing before check 7 looks inside a face. The whole of `validate_geometry`, timed in a release build:

| Body | Before S9 | With S9 |
|---|---|---|
| Block | 26 us | 117 us |
| Cylinder | 9 us | 47 us |
| Prism of 1000 sides | 7.1 ms | 33 ms |
| Sphere of one spline face | 0.12 ms | 0.88 ms |
| Extruded spline of 10 spans | 0.13 ms | 1.3 ms |
| Extruded spline of 100 spans | 1.1 ms | 12 ms |
| Two bicubic faces of 1 by 1 span | 0.05 ms | 0.43 ms |
| 5 by 5 spans | 0.05 ms | 5.1 ms |
| 10 by 10 | 0.05 ms | 18 ms |
| 20 by 20 | 0.05 ms | 67 ms |
| 50 by 50 | 0.05 ms | 0.40 s |
| 100 by 100 | 0.05 ms | 1.6 s |
| 10 by 10, one of the two with weights from 1 to 10 | 0.05 ms | 45 ms |
| from 1 to 100 | 0.05 ms | 0.15 s |
| from 1 to 1000 | 0.05 ms | 2.3 s |

The 2.3 s is one example. The time depends on how the weights are laid out: another layout with weights up to 1000 took 0.59 s.

Uneven weights add counts of points, each four times as long as the last. If every face goes to 128 points a piece, that is 273 times the looks of the first two counts: 5 s for the 10 by 10 spans, and by calculation 7 minutes for 100 by 100.

**When it matters.** For a body with a large freeform face, such as a scanned or fitted one, and for bodies of many spline faces, when they are checked after every operation. `extrude_solid` and `revolve_solid` check what they build, and `check_operands` both operands of a boolean. The surfaces that the first two make have knots in one direction, and none or few in the other.

**Options**

1. **Leave it** until a real model shows it. Recommended.
2. **Integrate polynomial pieces exactly,** with the count of points that their degree needs, once: 5 by 5 for a bicubic, in place of 4 by 4 and 8 by 8, so about a third of the time where the p-curves are straight. Needs the degree from `Surface`.
3. **A limit on the looks in all,** past which a shell is undecided. That bounds the time, and refuses more good solids.
4. **Start from the largest faces,** and stop once the rest cannot change the sign. It needs a bound on a face's part from its box.
5. **Take the volume from the operation that built the body,** where it knows it. The check then no longer looks at the body itself.

**Cost.** Options 2 to 4 are inside crates/topology/src/measure.rs, with no change to the API.

**Source.** S9.


## The area's error does not cover a few ulps of evaluation

**Limit.** The error that `face_area`, `shell_area` and `area` return covers the quadrature and the rounding of the sums, but not `evaluate` and `derivatives` being a few ulps off, as the doc comment of `Measure` says. No case is known where that part is larger than the margin.

The release-4 stress run reported such cases (finding VA-1, issue #279): up to 3.7 times the bound, about 3.5e-14 of the area, on rotated cylinders and half-cylinders about 1000 mm from the origin. That was not evaluation rounding. The test bodies gave a seam or an upright a p-curve of unit speed in `v` over the domain of its 3D line, whose length is the distance between two placed vertices and differs from the nominal height by about ulp(|origin|); the rims were at exactly `v = height`. The loops did not close in (u, v), so the bodies had another area than the nominal one the sweep compared with. Against the body as built, the error held in every case (worst 0.27 of the bound). The builders are fixed and the far-origin sweep is a test (crates/topology/tests/area_far_from_origin.rs). The first run's case on a rotated cylinder of radius 4.089 mm and height 3.599 mm (7 to 20% over the bound) has the same cause: replayed, it fails only in a frame about 1365 mm from the origin, and against the body as built it is at 0.07 of the bound.

**When it matters.** A caller that relies on `|exact - value| <= error` holding strictly at a target near the rounding floor, on a surface whose evaluation loses more digits than a plane's or a cylinder's does.

**Options**
1. **Leave it and keep the documented exclusion,** until a case shows the excess on a body whose loops close. Recommended.
2. **Widen the bound by a few ulps of each sample's magnitude,** as `EVALUATION_ROUNDOFFS` already does for volume: the area's integrand has a `reach` of 0 today (crates/topology/src/measure.rs, `Integrand::at`), and giving it `|S_u| |S_v|` would add `EVALUATION_ROUNDOFFS·u` of it to the rounding term.
3. **A per-surface evaluation bound,** from each surface's own formula (a rotated quadric, a spline by degree). Tighter, but needs a bound for every surface type.

A term in the magnitude of the evaluated points, which issue #279 first asked for, is not needed for the analytic surfaces: on their area's path nothing reads a position, only `S_u` and `S_v`, which come from the axes and radii. A `NurbsSurface` is different: its derivatives come from absolute control points, so their rounding grows with the distance from the origin. That case is untested.

**Cost.** Option 2 is a term in `face_measure` and a re-run of the boundary tests whose expected errors are exact; option 3 is a method on `Surface`.

**Source.** Release-4 stress run (finding VA-1), recorded in PR #271; size and the far-origin case from the rerun on the freeze commit 7469308 (#275). Cause found and the builders fixed in M1a (issue #279).


## The error of a measure does not cover p-curves that are off their edges

**Decision for GP:** whether the error of a public result is to cover this changes what it means.

**Limit.** `area`, `volume` and the measures of a face and a shell integrate over each face as its p-curves bound it. A loop whose p-curves do not meet in (u, v) is closed by the straight segment from each one's end to the next one's start, which until M1 was left out. A p-curve may still be off its edge by just less than the edge's tolerance, and then two faces that share the edge do not meet in space. The volume takes what is between them times its distance from the origin of the model. The returned error has no term for it. `test_bodies::measure` does not show the effect of the distance: it measures a volume about a vertex of the body and not about the origin, so it does not agree with `topology` there.

Measured on unions, intersections and differences of two random boxes through the boolean, against the volume of the exact boxes, with a vertex or an edge of one near a face or an edge of the other, or a face of each nearly flush, apart or overlapping by nothing to 1.3 tolerances. The boxes had sides of 1.5 to 6 mm or of 9 to 36 mm and were placed within 8 mm of the origin or 1 m from it. The largest differences, in mm³:

| Tolerance, distance | Sides 1.5 to 6 mm | Sides 9 to 36 mm | Before the loops were closed |
|---|---|---|---|
| 1e-5, origin | 1.2e-10 | 5.0e-10 | 2.3e-3 |
| 1e-5, 1 m | 1.4e-8 | 1.5e-8 | 7.8e-2 |
| 2^-10, origin | 9.1e-7 | 4.6e-6 | 0.19 |
| 2^-10, 1 m | 1.2e-4 | 1.2e-4 | 7.0 |

These are the largest of one sample of about 65000 results and not bounds; another sample found 1.7e-8 and 1.4e-4 mm³ at 1 m. Many placements are refused, but bodies came back at every size of gap, and the largest differences were mostly from half a tolerance to one. The errors returned were up to 7e-12 mm³ at the origin and 7e-10 at 1 m for the smaller boxes, and 1.2e-9 and 2.3e-8 for the larger.

Areas are off too: for intersections of two boxes at general angles the largest differences found in samples, not a bound, were about 4e-8 mm² at a tolerance of 1e-5 and 6e-5 mm² at 2^-10, against returned errors of about 2e-12 mm². The samples leave out boxes tilted against each other by about a tolerance over their size, where the boolean itself drops slivers within tolerance.

**Where the boxes meet exactly** the same sample found values off by more than their error too: within 8 mm of the origin by up to 3.2e-8 mm³ at 2^-10, and 1 m out, at either tolerance, by up to 3.7e-10 mm³ for the smaller boxes and 2.1e-9 for the larger, past the error by up to 2.8e-10 and 5.3e-10. Part of what is left far out is the evaluation bound of "Volume far from the origin loses accuracy".

**An ordinary oblique cut is far worse than the near-miss boxes.** A cylinder of radius r and height 3r, cut through its middle by a plane tilted from its caps (the intersection with a block, which keeps exactly half), with the plane tilted towards +y, was off by these amounts in mm3 when built at (1000, -1000, 700) mm, about 1.6 m from the origin, and within a factor of 1.1 of them at (0, 1000, 0). The errors returned are those of `MeasureOptions::default` at (1000, -1000, 700):

| r, tilt | Tolerance | About 1.6 m out | Error returned there, at most | Moved home first |
|---|---|---|---|---|
| 1, 0.3 rad | 1e-5 | 6e-4 | 3e-7 | 1.3e-7 |
| 10, 45 degrees | 1e-5 | 1.1e-2 | 2e-8 | 2.4e-5 |
| 50, 0.3 rad | 1e-5 | 9e-2 | 3e-7 | 9.8e-4 |
| 1, 0.3 rad | 2^-10 | 0.16 | 3e-7 | 1.9e-5 |

The error returned does not cover it. The size of the effect depends on the direction from the origin, and on the direction of the tilt: straight up the axis of these cylinders there was none, and with the plane tilted towards +x the cut of r = 1 at (0, 1000, 0) was off by only 1.5e-5 at the default tolerance. **The way round it** is to move a copy of the body home with `Body::transform` and measure that. The result then matches the same cut built at the origin, although the error returned may still not cover what is left.

**A sliver near the origin can be past both errors.** Measured for M1 on the lens that two parallel cylinders of radius 3 and 2 mm share, with their axes 5 - 2T apart, 7 mm high, at the tolerance T = 2^-17 mm. The lens is 1.5e-5 mm thick and its volume is 8.6e-7 mm³. Against the closed form, in ten placements of the seams and the feet (all with the first axis through the origin):

| Measure | Off by, in mm³ | Its error |
|---|---|---|
| `volume`, where the lens is | 2.0e-15 to 8.2e-15 | 1.2e-15 |
| `volume`, moved to have a vertex at the origin | up to 4.4e-17, past the error in 2 of the 10 | 3e-18 to 1.2e-17 |
| `test_bodies::measure` | 2.6e-15 to 2.3e-14 | 8.6e-17 (relative 1e-10) |

These are one sample, not bounds.

With both seams towards +x they are off by 5.1e-15 and 1.6e-14. That is `volume`'s limit above, and most of it goes with the move. `test_bodies::measure` is no better for the move: it asks no integral for less than a floor of rounding, which for a body this thin is more than 1e-10 of its volume (see the notes of crates/test-bodies/src/measure.rs). So the test that compares the two, crates/kernel/tests/measure_agrees.rs, leaves the lens out, and moves a copy of every other result as above before it compares volumes.

**When it matters.** A body whose p-curves were fitted or snapped, more the farther it is from the origin and the larger the tolerance. It takes no special shape: an oblique cut of a cylinder is enough.

**Options**
1. **Measure each shell about a point near it,** so that a sliver counts times the size of the body and not its distance from the origin. Recommended. It breaks `shell_volume` being the exact sum of `face_volume`, which tests hold it to, or needs the point in `MeasureOptions` (option 1 of "Volume far from the origin loses accuracy").
2. **A term in the error:** for each edge, a bound of what is between its two p-curves. The error then stays true, and cannot go under that share, so tight targets fail for such bodies.
3. **Add what is between each p-curve and its edge to the value,** as option 1 of "Slack p-curves can turn the sign of a thin ring".
4. **Leave it as it is.**

**Cost.** Options 1 and 2 change public results; option 1 may add to `MeasureOptions`. Option 3 is a pass over the halfedges.

**Source.** M1a (issue #279), and the change that closed the loops.


## Nearest point on an ellipse can miss a pair of stationary points near a cusp

**What.** `Ellipse::nearest_point` finds the stationary points of the squared distance from the sign changes of its second derivative on a 64-cell grid of the full turn, then bisects. A minimum and maximum of that derivative falling inside one cell are missed, which can only happen for a point within a hair of a cusp of the evolute, or for an ellipse very nearly a circle.

**When it matters.** An arc of a nearly circular ellipse whose best interior foot is one of the missed points, for a point close to an evolute cusp. The distance error there is third order in the offset from the cusp.

**Options**
1. **Keep the grid and document it.** Recommended until a case shows it.
2. **Solve the quartic for the stationary points in closed form** (the standard reduction of the foot-point condition to a quartic), with a root polish, so no point can be missed.
3. **Refine the grid adaptively** where the second derivative is small.

**Cost.** Option 2 is a contained change inside `nearest_point.rs`, with the existing brute-force tests as the oracle.

**Source.** P5-4 (nearest point).


## The fold check samples the profile's reach and the path

**What.** The reach of the profile toward the centre of curvature is the maximum of a rational function, found by 32 samples per knot span and a golden-section refinement of the best; the check runs at the sections and at three samples per span, not between them.

**When it matters.** A bend that peaks between samples, or a profile curve with several local maxima of its reach within one knot span.

**Options**
1. **Keep the sampling.** Recommended until a case shows a fold missed.
2. **Find the maximum exactly,** by Bezier decomposition and the roots of the derivative of the reach.

**Cost.** Option 2 is a root finder for rational polynomials of the profile's degree, per segment and parameter.

**Source.** P4-17 part 2, PR #261.

## A vertex is found on a spline by sampling

**What.** The parameter of a vertex on a spline edge is found by sampling the distance in each knot span, `8 * (degree + 1)` samples, refining each local minimum by bisection, and taking the first parameter that is within the tolerance for the start vertex and the last for the end. A curve that passes the vertex twice between two samples is missed, and a curve that passes a vertex more than once gives the widest part.

**When it matters.** A curve that loops back within a span, or a vertex at a self-crossing. Neither comes from the kernel's own export.

**Options**
1. **Keep the sampling.** Recommended until a file shows a missed vertex.
2. **Bezier decomposition,** with the roots of the derivative of the squared distance on each piece, which finds every minimum.

**Cost.** Option 2 is a rational root finder, as for the fold check above.

**Source.** S5.

## Loops with a p-curve of an outside type are not wound

**What.** `validate()` skips the winding of a loop with a p-curve, an edge's or a marker's, that is not a `Line2`, `Circle2`, `Ellipse2` or `NurbsCurve2`. Such a type has no record, and `Curve2` gives no area to certify.

**When it matters.** When a caller builds bodies with their own p-curve types. The kernel makes none, and such a body cannot be saved.

**Options**

1. **Leave it.** Recommended: no kernel operation makes one.
2. **Refuse such a loop** with a fault of its own, which adds to the public `Fault`.
3. **Ask `Curve2` for a bounded area,** which adds to the public trait.

**Cost.** Option 2 is small; option 3 is a method and a bound for each outside type.

**Source.** S8a, S8b, S8.

## Test support

### The oracle for touching bodies sees upright prisms only (test-bodies `touching`)

**What.** `test_bodies::touching` takes discs and polygons, each times a range of heights. It has no drum that lies or leans. It does not see contact along a level circle: a drum of radius 2 that stands on a plate with a hole of radius 2 is said to make a body with it. It refuses by a panic a scene with two features that are more than 1e-11 and less than 1e-6 apart, and a circle of a radius over 1e7 times the radius of the probe circle: 1000 mm in most scenes, less where another feature is under 2e-4 off. It refuses a circle of a radius under 100 times that of the probe circle too: 0.01 mm in most scenes. Whether a result is a body is also refused where two curves through a point part so slowly that the probe circle cannot pass between them clear of rounding: a touch off by 9e-12 with another feature under 2.4e-5 off a circle of radius 2, two circles that touch from inside with radii 1e-6 apart, or small features far from the origin. Such a scene is refused even though its volume is computed.

**When it matters.** A test of P5-41 with a wall that leans, a rim on a rim, or a gap under 1e-6.

**Options**
1. **Add the cut of the probe circle by each new kind of wall, when a test needs it.** Recommended.
2. **Ask at the points of level circles too**, by cutting the probe in the plane across the circle.

**Cost.** Option 1 is a few lines of test code a surface. Option 2 is a second kind of probe.

**Source.** P5-41, part 1.

### The solid-angle oracle near the surface (test-bodies `measure`)

**What.** `solid_angle` takes out the peak of its field with polar coordinates about the surface's nearest point to the query point, found from the best of a 17 × 17 grid of samples and polished by Gauss-Newton. The tests check it to within `1e-5` of 4π or 0 for a box and a cylinder down to a distance of `1e-7` mm (measured: under `1e-7`). Three limits remain. First, a surface with several local minima of the distance near the point (a thin torus, a point between two sheets of a spline, a point on the axis of a tall tube) has peaks the rule does not take out. The 17 × 17 grid finds a second local minimum nearer than a quarter of the surface's size and the oracle fails with `OracleError::Ambiguous`, and so refuses, instead of guessing. A minimum that falls between grid samples is not seen (not tried), and can then give a wrong angle, not only a timeout. Second, a point nearer than about `1e-9` of the body's size is under the rounding of the coordinates, and the angle there is rounding (and `1e-7` mm is the nearest the tests check). Third, for a point on a curved face the integrand is singular at the point and the result is only about right. A debug build takes 0.3 to 2 s a point.

A point near a curved wall can also get an angle that is well off, with no error. In a review, a half cylinder of radius 0.361 mm seen from `1e-7` mm inside its wall, at (-1e4, 1.5e5, 1.5e5) mm, gave 11.355 where 4π is right, and a cylinder of radius 15.9 mm seen from 2.2e-7 mm inside gave 12.508.

**When it matters.** Phase-5 tests whose points lie at the tolerance from a spline or a torus; a boolean test that asks for many points.

**Options**
1. **Keep it and document it.** Recommended until a test needs a surface of that kind.
2. **Take out the peak of every local minimum of the distance**, from all grid cells whose sample is a local minimum, splitting the radial rule at each.
3. **Split on the surface's own faces' bounding boxes** and take the closed-form solid angle of a planar polygon where a face is flat.

**Cost.** Option 2 is a contained change in `measure.rs`: the foot becomes a list and each is a piece of the inner integral. Option 3 adds a second code path.

**Source.** P5-9 (measure a body, in test support).

### The oracle can miss structure finer than its first samples (test-bodies `measure`)

**What.** An integral starts from 8 pieces of 5 Gauss points each. An integrand with a feature that falls between those 40 samples of a range is taken not to have it, as with any rule that samples.

A piece with a knot inside it can likely also stop halving too early.

**When it matters.** A surface or function with a feature narrow against its domain, such as a spline face with many knots. In a review's 400 random extrusions and revolutions, volumes of extruded cubic splines with 45 or more control points were up to 5.4e-8 off, relative, with no error returned, where the module asks for about 1e-10. The cause is not confirmed.

**Options**
1. **Cut the first pieces at the surface's knots.** Recommended.
2. **Start from more pieces.** Every integral pays for it.

**Cost.** A change in `integrate` and `round_loops`; bits of results move.

**Source.** Found while fixing the linear shortcut of the oracle (P5-9's code).

### The oracle can time out on a small face of a long body (test-bodies `measure`)

**What.** The least error asked of an integral is the coordinates' rounding over the size of the whole body, not of the face. `face_integral` over a face that is small beside its body can then ask for less than the face's own rounding, and fail with `OracleError::TimedOut`. It is an error, not a wrong value, and `volume` and `area` of the same bodies were right. In a review, the flux from a vertex over the end face of a tilted block of 1000 by 0.1 by 0.1 mm at (7e5, -3e4, 12.5) mm timed out, as did that of one of 1000 by 1 by 1 mm at (1e5, 1e5, 1e5), and 58 of 7674 single-face fluxes of random thin blocks.

**When it matters.** A test that measures one small face of a long, thin body far from the origin.

**Options**
1. **Take the floor of a single face across that face.** Recommended: `coordinate_noise` of the face's own vertices and edge middles, for `face_integral` only. Tried on the two end faces above, which then finished.
2. **Keep it and document it.**

**Cost.** Option 1 is a few lines in `coordinate_noise` and `face_integral` in `crates/test-bodies/src/measure.rs`, and a far end face as a test.

**Source.** Found while fixing the linear shortcut of the oracle (P5-9's code).

### The measuring oracle does not read collapsed-side markers (test-bodies `measure`)

**What.** `test_bodies::measure` integrates along the p-curves of a loop and along the straight step from each one's end to the next one's start, which stands in for a marker's path. A step of more than half a turn of a surface that closes on itself is taken as no gap, so there the path is missed: from `(0.05, 0.02, 0.97)`, inside the unit sphere near its pole, `solid_angle` gave 9.07 where 4π is right, as it integrates along rays from the nearest point, where a path at constant `v` counts too. `area` and `volume` miss such a path only at a constant `u` of a surface closed round in `v`.

**When it matters.** A test that uses the oracle on a sphere or a cone near its pole or apex, or on a full turn whose profile runs along `u`.

**Options**
1. **Add each marker's path as one more side** where the loop's p-curves are gathered, as `Body::face_area` does. Recommended, before a test relies on it there.
2. **Refuse a body with a marker,** with a new `OracleError`.

**Cost.** Option 1 is a few lines in `crates/test-bodies/src/measure.rs` and a test. A body needs its markers set for it to help.

**Source.** Found while fixing the same omission in `face_area` (P4-19).

### The measuring oracle can take a curved integrand for a linear one (test-bodies `measure`)

**What.** `integrate` in `test_bodies::measure` first compares the midpoint rule on the whole range with the one on its two halves, and takes the integrand as linear if they are equal to the last bit. Three samples cannot show that. On a full turn of a spline they are at `u` = π/2, π and 3π/2, which are knots, and seen from a point of the axis the integrand is the same at all three and different between them. On a ball of radius 2 the inner integral was taken as linear at 153 of 199 values of `v`, and was up to 10% off there. Where rounding breaks the tie it is right, so the outer integral has jumps and runs until `OracleError::TimedOut`. If every tie held, it would give a wrong value without an error. `volume` measures from the body's first vertex, which is on the axis if the only vertices are poles.

**When it matters.** For `volume` of a ball or another body whose vertices are all on the axis, and for `face_integral` and `solid_angle` from a point of the axis. The tests of P4-26 measure the flux from a point off the axis, which takes 0.5 s and agrees to 14 digits.

**Options**
1. **Ask for a fourth sample** that is not placed evenly with the others, and take the shortcut only if it is on the line as well. Recommended, in a PR of its own: many tests rely on this measure, and some on exact values for boxes, where the fourth sample must not add rounding.
2. **Measure from a point off every vertex** in `volume`. That avoids this case and leaves the flaw.

**Cost.** Option 1 is a few lines in `crates/test-bodies/src/measure.rs`, a test with a symmetric integrand, and a run of every crate's tests that use it.

**Source.** P4-26, part 1.

## Loft end and neighbour tests lost cases when they were condensed

**What.** Four loft-end tests on `gpullela/dev` check fewer cases than their originals on the abandoned branch `aws/loft-end-neighbour`. `the_vectors_scale_with_the_radius_over_six_orders_of_magnitude` checks only T1 at one latitude; the original also checked T2, three latitudes and agreement between the extreme radii. `across_scaled_by_a_power_of_two…` lost its plane case. `an_across_that_is_zero_or_not_finite_is_invalid_direction` lost the signed-zero and mixed-infinity cases. `a_slanted_across_on_a_plane…` lost its two-piece case and the check that vectors agree at joints. Dev also has no Display test for `PathCountMismatch` or `SectionOffSurface`.

**When it matters.** A change to the end-vector code that breaks only T2, a sign of zero, or a joint between pieces would not be caught.

**Options**
1. **Add the dropped cases as new tests**, leaving the existing tests as they are. Recommended: tests only, cheap.
2. **Leave it.**

**Cost.** One test file in `crates/construct/tests/`; the originals are on the branch `aws/loft-end-neighbour` (tip `aafc8614f96486b4a7dfa947c3ea06cbe24d33db`).

**Source.** PR #265 (loft-end-neighbour test salvage).

## One term of the rational area bound has no test that would catch a wrong sign

**What.** In `crates/nurbs/src/rational_area.rs`, `data_error` adds a derivative-radius term into the bound. Flipping its sign makes the bound about 27% smaller, and every test still passes. On a 4-span rational quadratic with an area of about 3.07, the bound drops from 9.06e-14 to 6.57e-14 while the value is unchanged. The sign is right as written, since the radii add, so this is a test gap, not a bug. Two other surviving mutants in `chord_area.rs` (the span-count filter, and `<=` against `<` in the weight check) were shown to be equivalent, so they need nothing.

**When it matters.** A change that wrongly shrinks this term would give an area bound that is too small by a few units in the last place, and no test would fail.

**Options**
1. **An inline `#[cfg(test)]` unit test of the bound's terms.** Call `data_error` on a fixed piece and compare each term with a hand-computed value. Recommended: the public API cannot reach the difference, because the true error, a few ulps, sits far below the bound, and the bound is mostly the quadrature remainder.
2. **A black-box test against a high-precision reference** with a near-tight bound. That needs exact or extended-precision arithmetic, because an f64 reference is as noisy as the gap.
3. **Leave it.**

**Cost.** Option 1 is one test module in `rational_area.rs`, a few dozen lines.

**Source.** Release-4 freeze mutation checks on `fa21360` (mut-2, mut-5, mut-11); the mutants and the probe are kept outside the repository.

## A sweep check at an exact tie has no test

**What.** In `crates/construct/src/sweep.rs`, `nearest < tolerance.linear()` (in `sweep_loops`, whether a section is added) behaves differently from `<=` only when the two sides are equal to the last bit. Changing the comparison leaves every test passing. It is a computed value (a profile-to-profile distance after rotations and square roots), so the public API cannot set up the tie, and the check has no unit test of its own. The other such check, `error <= self.error / 2.0` in `Halved::count`, is now pinned by the unit test of the two stall counts. Four other surviving mutants in this run (`rational_area.rs:195`, `step` `import/spline.rs:196`, `sweep.rs:304` and `sweep.rs:221`) were shown to be equivalent, so they need nothing.

**When it matters.** Only if a later change moves the comparison on purpose or by accident; the effect is one more or one fewer section at an exact float tie.

**Options**
1. **Leave it.** Recommended: the tie cannot happen through the public API, and the choice of `<` or `<=` at it changes nothing a caller can see.
2. **Extract the condition into a small private function** and pin it with an inline `#[cfg(test)]` test exactly at, just under and just over the boundary.

**Cost.** Option 2 is a small function and one inline test in `sweep.rs`.

**Source.** Release-4 freeze mutation checks on `7469308` (mut-27, mut-29); the mutants and logs are kept outside the repository.

## Body::transform checks only vertices against the dynamic range

**What.** `Body::transform` refuses a move that puts a vertex coordinate at or past `1e11` times the linear tolerance, but does not hold curves or surfaces to that limit. A face whose surface bulges well past its vertices (a large spherical cap, a spline face), or an edge whose curve does, can end up partly past the limit while every vertex is inside it.

**When it matters.** Only for a body within about its own size of the limit (1 km at the default tolerance), with a face or edge reaching past its vertices. The rounding there is still four digits under the tolerance at the limit, so it is a loss of guard band, not of correctness.

**Options**
1. **Check each moved edge's curve over its domain with `Curve::bounding_box`.** Recommended: curves end at their vertices, so the box is close; a circle's box is its whole circle, which can refuse a little early.
2. **Also check each face's surface box.** A surface's domain can run well past its faces (a test body's cap plane reaches twice its radius), so this would refuse bodies that are in range; it needs the face's own extent, which no function gives yet.
3. **Leave it.**

**Cost.** Option 1 is a few lines in `crates/topology/src/transform.rs` and boundary tests with an arc at the limit.

**Source.** PR #300 (task G2, `Body::transform`).

## The cell oracle counts non-manifold pieces by one convention only

**What.** `test_bodies::cells` joins two cells, inside or outside, only when they share a face. Where a result is not manifold, its lump and cavity counts follow that choice: two cubes on one edge are two lumps, and two gaps on one corner are two cavities. Joining by edges or corners as well would give one. `genus()` returns `None` there, and `boundary_euler()` counts a shared edge or corner once. `cavities()` walks every empty cell of the bounding box, so its cost grows with that box's volume, not with the number of cells.

**When it matters.** When a later task compares the kernel's count of lumps or shells for a non-manifold result (P5-40's 116 non-manifold unions) with the oracle's, if the kernel joins pieces at an edge or corner; and for oracle cases with cells far apart, where the bounding box is large.

**Options**
1. **Leave it.** Recommended: the draft's table classes a non-manifold result as such before counting lumps, and the cells reproduce that table exactly; a different count belongs with the kernel's own rule for non-manifold results, once there is one.
2. **Add a count that joins at edges and corners too**, for comparison with a kernel that does.
3. **Walk only the empty cells next to the solid**, flood-filling from them, so the cost follows the area.

**Cost.** Option 2 is a second neighbour list and a parameter; option 3 is about twenty lines in `cavities()`.

**Source.** P5-10, the cell oracle (`crates/test-bodies/src/cells.rs`).

## The diagonal-cell oracle cuts quarters along y only

**What.** `test_bodies::diagonal_cells` makes prisms along y on cross-sections in x and z with whole-number corners and edges at multiples of 45 degrees, and whole blocks. It has no prisms along x or z, so it has no solid with slanted faces about two axes. It counts no cavities and no genus. Like the cell oracle, it joins two quarters only when they share a face. It lists the faces of every quarter, so its cost grows with the volume.

**When it matters.** When a test needs slanted edges about another axis without placing the bodies by a frame, or compares cavities or genus of a result with slanted faces.

**Options**
1. **Leave it.** Recommended: the tests of P5-37 turn the bodies with a frame, and the counts do not change.
2. **Add the cavity count and genus**, walking the empty quarters as the cell oracle walks empty cells.
3. **Cut each cell into 24 tetrahedra**, by all its face diagonals, for prisms along any axis.

**Cost.** Option 2 is about thirty lines; option 3 is a new set of pieces and faces.

**Source.** P5-37, the diagonal-cell oracle (`crates/test-bodies/src/diagonal_cells.rs`).

## Membership covers blocks and cylinders only, and rounds a general placement

**What.** `test_bodies::membership` answers inside, outside or in the band for a block or a cylinder placed by a frame. Two limits. First, a point's local coordinates are its offset from the frame's origin dotted with the axes, so under a placement that is not a quarter turn they carry rounding of a few ulps of the coordinates (about `1e-10` mm at 1 km); a point nearer the boundary or the band edge than that rounding can get the wrong answer, and with a band narrower than it, inside for outside. Second, there is no membership for the other test bodies (the half cylinder, the block with a blind hole) or for cones, spheres and tori.

**When it matters.** When a boolean test samples points with a band under a few ulps of its coordinates (about `1e-9` mm at 1 km); and when a later stage needs membership for the other test bodies or for the analytic shapes of G5 to G7.

**Options**
1. **Keep it, and take the band at least the linear tolerance in tests.** Recommended: the band the draft asks for is round every face, and the tolerance is far above the rounding.
2. **Add `Primitive` variants as the shapes are needed**: the blind hole as a block less a cylinder through `difference`, the half cylinder as a cylinder intersected with a block.
3. **Exact local coordinates**, by working in the frame's own axes through a rational or double-double dot product.

**Cost.** Option 2 is a few lines a shape and their hand-computed points; option 3 is a numeric routine for a gain no test needs yet.

**Source.** P5-10, the membership oracle (`crates/test-bodies/src/membership.rs`).

## Seeded placements rely on atan2 at one threshold, and restate transform's limit

**What.** `test_bodies::placements` makes every value with `+`, `-`, `*`, `/` and `sqrt`, so a seed gives the same placements on every platform, except at one point: `Frame::new` decides whether a hint is parallel to the z axis with `atan2`, which IEEE 754 does not require to be correctly rounded. A draw within a few ulps of the angular tolerance from parallel could be accepted on one platform and refused on another, and the rest of the sequence would then differ. Separately, the module restates `Body::transform`'s limit, `1e11` linear tolerances, as its own constant, since the topology crate does not export it.

**When it matters.** The first only if a test compares a seeded sequence across platforms and a draw lands at that threshold, which with the default angular tolerance of `1e-11` rad is far below one in a billion draws. The second if `Body::transform`'s limit changes; `a_block_of_full_reach_is_moved_by_every_placement_at_a_fine_tolerance` fails if the restatement is too loose.

**Options**
1. **Leave both.** Recommended: neither has a case a test meets.
2. **Draw general rotations without `Frame::new`'s check**, building the axes by Gram-Schmidt from two draws and refusing only a zero cross product, so the decision uses only correctly rounded operations.
3. **Export the limit from `topology`** (a public constant), so placements reads it instead of restating it. That adds public API to the kernel.

**Cost.** Option 2 is a few lines in `crates/test-bodies/src/placements.rs`; option 3 is one public constant and needs the owner's call.

**Source.** P5-10, the seeded placements (`crates/test-bodies/src/placements.rs`), #306.

## A NURBS part is measured by its control polygon

**What.** `Curve::restricted` on a `NurbsCurve` refuses a part whose control polygon is shorter than the linear tolerance. The polygon is never shorter than the curve, so no part that is long enough is refused, but a part a little shorter than the tolerance whose polygon is longer passes. The analytic curves measure their length as their constructors do, and `NurbsCurve::new` checks no length at all, so a spline shorter than the tolerance exists and is refused even over its whole domain. Separately, `shape-checks` has no contract check for `restricted`, so a new `Curve` type's parts are tested only by that type's own tests.

**When it matters.** The first when an edge on a strongly curved spline is split into a piece shorter than the tolerance and later code relies on every edge being at least that long. The second when a curve type other than the eight in the kernel gains `restricted`.

**Options**
1. **Keep the control polygon.** Recommended: cheap, and never refuses a part that is long enough.
2. **Measure the curve**, by a polygon inscribed in it at enough samples to bound the error, as `Ellipse` does, refusing only when that is under the tolerance.
3. **Add a `restricted` contract check to `shape-checks`**: the part's domain, its points at shared parameters, the type kept, and the end-outside and length errors.

**Cost.** Option 2 is a sampling loop with an error bound in `crates/nurbs/src/curve.rs`; option 3 is a check of a few dozen lines in `crates/shape-checks`.

**Source.** P5-3 (`crates/nurbs/src/curve.rs`, `NurbsCurve`'s `restricted`).

## Removed IDs are not remembered by a shared ID source

**What.** `Body::copy_from` refuses an ID that is live in both bodies, or, for bodies on unrelated sources, an ID at or below the target's `last()`. A source shared by both bodies keeps no list of IDs it gave out and that were then removed. So with a shared source, an entity removed from a body, or renewed with `renew_id`, can be copied back into it under its old ID (for example from an earlier `duplicate`), because nothing live clashes.

**When it matters.** When a feature tree holds an ID of an entity that was removed or renewed and a later copy puts a different entity under it. It cannot happen through `copy_from_with_new_ids`, which always takes new IDs, and a copy from an unrelated source cannot go below the target's `last()`.

**Options**
1. **Leave it.** Recommended: the body that is copied in is the same entity that left, which is what a caller meaning to undo a removal wants.
2. **Keep a set of retired IDs in the `IdSource`**, and refuse any ID in it. Memory grows with every removal.
3. **Keep tombstones in each `Entities` store**, so a body refuses its own retired IDs. The same cost, and a copy would need the target's tombstones merged.

**Cost.** Option 2 is a set behind the source's `Arc` and a lock or atomic structure; option 3 adds a field to `Entities` and to `Body::duplicate`.

**Source.** P5-6 (`crates/topology/src/two_bodies.rs`, `Body::copy_from`).

## Parent records go one step back and are bare numbers

**What.** Two limits of the parents an entity names.
- A list holds what the entity came from last. A piece of a split edge or face names the entity that was split, not that entity's parents, and an operator that removes an entity drops its list. Once the entity is gone, nothing in the body says what it came from.
- A parent is a number with no source. An ID that the body's source did not give out, or has not given out yet, can later name an unrelated entity: `copy_from` from an unrelated source keeps the lists as they are, and `from_record` does not advance the source past the parents. If `renew_id` gives an entity the number that its own list holds, the entity names itself and `validate_structure` refuses the body (`SelfParent`).

**When it matters.** The first, for a feature tree that follows a face back through several operations. The second, for a caller that mixes bodies from unrelated sources, or sets an ID of its own making.

**Options**
1. **Leave them.** Recommended: each operation's report says what became what, so a feature tree that keeps the reports can follow them back, and a model shares one ID source.
2. **Keep the lists of removed entities**, for the first. The record then grows with every operation, and needs a rule for dropping them.
3. **Advance the source past every parent on loading and copying**, for the second. It changes which IDs a loaded body gives out next.

**Cost.** Option 2 is a second list in `BodyRecord`, a format change. Option 3 is a few lines in `from_record` and `copy_from`.

**Source.** P5-6a (`crates/topology/src/store.rs`, `record.rs`, `two_bodies.rs`).

## The result checker sees only what its sign grid sees

**What.** The checker for intersection results (`crates/intersect/tests/support/mod.rs`) finds a missing branch from a sign change of the second surface's signed distance along the edges of a grid over the first surface, and a missing touch from grid nodes within the tolerance of the second surface. A touch that falls between nodes, with no sign change, is not seen, and neither is a loop of the result smaller than a cell. Where the tolerance is large against the surfaces, the band of nodes within it around a tangent line is wider than a cell, and the contact rule then asks less of the result than it should.

The checker also does not look at three kinds of damage: a `contact` flipped between `Tangent` and `Transversal`; a crossing point dropped from a result whose curves still cover it; and an isolated point that lies on a reported curve (its kind is wrong, but only a listed curve is compared, not the polyline). Nor does the checker look at a stated `error` that is too large: it takes `error` as an upper bound only on what it measures, so an inflated or slightly negative `error` passes, though the edge built from it would take that as its tolerance.

**When it matters.** When a task after P5-11 (P5-13 to P5-15, P5-56) must catch a result that lacks a small loop or a touch away from a grid node, for example two cylinders whose axes pass at nearly the sum of their radii.

**Options**
1. **Keep the grid**, and have each such task add the cases it needs with nodes placed on them. Recommended: the checker stays deterministic and simple.
2. **Refine the grid** near cells where `|f|` is small, by a few levels of subdivision, so that a minimum of `|f|` is found and compared with the tolerance.
3. **Add the missing rules**: parallel normals at curve samples for `contact`, a crossing wherever two reported curves pass within the tolerance of each other, and an isolated point within the tolerance of a curve's polyline.

**Cost.** Option 2 is a recursive cell search of a few dozen lines in the support module; option 3 is three rules and their damaged cases.

**Source.** P5-11 (`crates/intersect/tests/support/mod.rs`).

## The result checker refuses a coincident result of a partial curved patch

**What.** For a `Coincident` result the checker (`crates/intersect/tests/support/mod.rs`) reads the second normal at the nearest point of the second patch. Where the second patch covers only part of the first, such as part of a turn of one cylinder, the nearest point is on an edge with another normal, and a right result is `FacingWrong`.

**When it matters.** When a test gives the checker two curved surfaces that are one, the partial one second. The P5-14 tests give it the partial one first.

**Options**
1. **Read the normal at the foot on the second carrier.** Recommended: facing is a property of the carriers.
2. **Keep giving the partial patch first.**

**Cost.** Option 1 is a carrier projection for each surface kind in the support module.

**Source.** P5-14 (`crates/intersect/tests/surface_cylinders.rs`).

## A closed form that misses the tolerance is refused, not fitted

**What.** `intersection_pcurve` takes `closed_form_pcurve`'s answer wherever there is one, measures it against the curve, and refuses it if it is further off than the tolerance. A closed form is the p-curve of a projection, so a curve that is slightly off its surface can be nearer to a fit than to the closed form: a line on a cylinder that is tilted round the axis follows it in `u`, where the closed form keeps one angle. No fit is tried.

**When it matters.** When P5-13 builds a line or circle from two surfaces that only meet within tolerance, and does not place it square or parallel to the surface itself.

**Options**
1. **Have the caller build the curve square or parallel to the surface**, from the surface's own axes. Recommended: the closed form is then exact.
2. **Fit when the closed form is refused.** It gives a spline p-curve where a line was expected.

**Cost.** Option 2 is a few lines in `crates/intersect/src/pcurve.rs` and a test.

**Source.** P5-12 (`crates/intersect/src/pcurve.rs`).

## A line just outside a patch is not found

**What.** `intersect_surfaces` cuts a line to the part inside both patches, allowing for rounding only. Two faces whose edges are meant to meet but miss by less than the tolerance, so that the line where their carriers cross is just outside one patch, give `Empty`. So does a circle or an ellipse that misses a patch by less than the tolerance, such as a circle just past the rim of a cylinder. A miss within the rounding is still a touch, and the rounding grows with how far the shapes are from the origin of space, so such a miss can be found where the shapes are 10 m out and not at the origin.

**When it matters.** When P5-22 and P5-28 look for the edge two faces of different bodies share to within the tolerance, such as two imported boxes side by side.

**Options**
1. **Cut to patches widened by the tolerance, and clamp the p-curve to the domain**, with the clamping in the stated error. Recommended: results stay inside the domains, as `SurfaceIntersection` says.
2. **Leave it**, and have the face operations intersect edges with faces too.

**Cost.** Option 1 changes `crates/intersect/src/surfaces/clip.rs` and builds a p-curve that is not the plain closed form.

**Source.** P5-13 (`crates/intersect/src/surfaces/clip.rs`).

## A very long ellipse is refused

**What.** A plane almost along a cylinder's axis, but not so near that `intersect_surfaces` reads it as along, cuts an ellipse `r / cos a` long. Once `64 * f64::EPSILON` times its reach from the origin of space is the tolerance or more, its points are not known to within the tolerance, and the result is `ToleranceNotMet`: with the default tolerance of 1e-5 mm, at tilts under about 4e-9 rad for a radius of 2 mm and a plane 1 mm from the axis, and under about 1.4e-5 rad for a radius of 1e4 mm, where it matters more. The limit is cautious: the points are likely rounded by far less than the 64 units it allows. The fit of the p-curve can refuse a long ellipse on a large cylinder sooner, and a steep one there takes seconds (836 knots, 5 s in a release build at a radius of 1e4 mm and 1.5 rad).

**When it matters.** When a tall cylinder meets a face that is meant to be along its axis and is off by a tiny angle, as imported walls can be.

**Options**
1. **Give the p-curve on the cylinder exactly**, `u = phase + t` and `v = v0 + A cos t`, as a new kind of 2D curve. Recommended for the cost of the fit; a new public curve and record.
2. **Return a line where an arc is straight to within the tolerance**, which also settles the very long ellipse, though not its whole turn.

**Cost.** Option 1 adds a `Curve2`, its record and a row in `closed_form_pcurve`. Option 2 is a change to `crates/intersect/src/surfaces/plane_cylinder.rs` and to which curves a caller can get.

**Source.** P5-13 (`crates/intersect/src/surfaces/plane_cylinder.rs`).

## The ends of a long arc near a cylinder's silhouette are poorly placed

**What.** A long ellipse meets an edge that runs along the side of its cylinder at a very flat angle. Rounding the edge or the surfaces by `d` moves the arc's end by up to about `d / (sin x cos a)`, with `x` the angle round the cylinder from where the ellipse turns back and `a` the angle between the plane's normal and the axis, whose cosine is small for a plane nearly along the axis. On a radius of 1 mm, a tilt of 2.8e-5 rad and an edge 1e-5 mm inside the silhouette, that is 8e6 times `d`: after a move of 10 m the end can be several tolerances from where it was. Where an edge is within the rounding of the farthest the ellipse goes, the two are taken to touch in a point, which may leave out millimetres of arc that the exact shapes share.

**When it matters.** When the face operations split a long face along such a curve and match its end to a vertex.

**Options**
1. **Take the end from the edge it meets**, intersecting the neighbouring faces' curves, when the face operations need the vertex. Recommended: no change here.
2. **Return a line where the arc is straight to within the tolerance**, whose ends are no worse placed than a line's.

**Cost.** Option 2 is the change of the entry above.

**Source.** P5-13 (`crates/intersect/src/surfaces/arcs.rs`).

## A shallow cut is reported as one touching line

**What.** A plane that cuts a cylinder of radius `r` by less than the tolerance `T` gives one `Tangent` line where that line is inside both patches, though the two lines of the cut are up to about `sqrt(2 r T)` to each side of it: 0.45 mm for `r` of 10 m. The P5-11 checker rejects that once it is more than 0.01 mm. Where the lines of the cut are returned instead, the part of the touching line beyond them is dropped. A patch that holds neither, only surface within `T` of the other, gives `Empty`.

**When it matters.** When P5-22 and P5-28 build edges on large, nearly touching faces, such as a wall resting on a tank.

**Options**
1. **Leave it.** Recommended: the two surfaces are within the tolerance of each other all the way between the lines.
2. **Return the two lines whenever they are further apart than the tolerance**, as `Tangent` lines, and keep one line only below that.

**Cost.** Option 2 is a change to `crates/intersect/src/surfaces/plane_cylinder.rs` and to what a touching result means.

**Source.** P5-13 (`crates/intersect/src/surfaces/plane_cylinder.rs`).

## A cut about as deep as the rounding is lost, or its lines are poorly placed

**What.** A plane's distance from a cylinder's axis is only known to about `64 * f64::EPSILON * size`, with `size` how far the patches reach from the origin of space: 3e-11 mm for shapes 1 m out and 3e-10 mm at 10 m. That is about how far rounding shifts two surfaces against each other when they are moved rigidly. `intersect_surfaces` reads a cut no deeper than that as touching, whatever it was before the move, though on a radius of 1e4 mm each of its lines can be 2.4e-3 mm, 240 times the tolerance, to its side of the touching line, so 4.8e-3 mm from each other. The result is the touching line, and `Empty` if the patches hold a line of the cut and not the touching line. A cut a few times deeper has lines whose place is uncertain by about as much: a depth `d` known to `e` puts a line `sqrt(2 r d)` from the touching line to within about `sqrt(2 r d) e / (2 d)`, which for a radius of 1e4 mm and a depth of 1e-9 mm can be about the tolerance. After random moves of up to 10 m, the lines of a cut that deep came out up to about twice the tolerance from those of the unmoved surfaces. The rounding allowed for a line is capped at the tolerance, so a shared edge on such a line can be lost. A cut between the rounding at the origin and the rounding far out is a cut at one and touching at the other.

**When it matters.** As for a shallow cut, on large faces far from the origin: P5-22 and P5-28 building edges on nearly touching faces of a large tank.

**Options**
1. **Leave it.** Recommended: the surfaces themselves are only that accurate, so no result can be better.
2. **Refuse a cut between the rounding and some multiple of it**, as `ToleranceNotMet`, so that a caller knows the lines are not settled. A change of the public error's meaning.

**Cost.** Option 2 is a few lines in `crates/intersect/src/surfaces/plane_cylinder.rs` and a test, and a new case for every caller of `intersect_surfaces` to handle.

**Source.** P5-13 (`crates/intersect/src/surfaces/plane_cylinder.rs`).

## Planes that are one only where both patches reach are reported as crossing

**What.** Two planes are `Coincident` if one whole patch is less than the tolerance from the other's plane. Two patches that overlap in part, tilted so that the gap stays under the tolerance over the overlap but not over either whole patch, give the line where the carriers cross instead, whose position is poorly determined.

**When it matters.** For coplanar faces of imported bodies that overlap in part. A boolean measures the gap over the shared part itself where two flat faces leave a contact (P5-38, `overlapping` in `crates/kernel/src/edge_contacts.rs`), but `intersect_surfaces` still judges the whole patches, and faces tilted by about the tolerance can be refused (see "Flush faces: what is left").

**Options**
1. **Measure the gap over the shared region**, the first patch clipped by the second projected onto it, and over the second by the first. Recommended once such faces show up.
2. **Leave it.**

**Cost.** Option 1 is a convex polygon clip of some 30 lines, with a rule for patches that do not overlap and a change to the checker, which measures over the first patch.

**Source.** P5-13 (`crates/intersect/src/surfaces/plane_plane.rs`).

## One touching line stands for lines far from it where one cylinder is inside the other

**What.** Two cylinders with parallel axes, radii that differ by the tolerance or more and circles that are less than the tolerance from touching give one `Tangent` line, by the rule of a plane along the axis, although they may still cut by less than the tolerance. With radii `r` and `s`, one inside the other, the two lines of that cut are up to about `sqrt(2 r s tol / |r - s|)` to each side of the line returned, and at most about the smaller radius: 0.4 mm for radii of 10 and 9.99 mm, 4 mm for 1000 and 999 mm and 134 mm for 10000 and 9999.9 mm with a cut of 0.9 of the default tolerance. The P5-11 checker reports such a result as `BranchMissing`.

**When it matters.** When the face operations need the edges where a liner or a sleeve just presses into a bore.

**Options**
1. **Leave it.** Recommended: the surfaces are within the tolerance of each other between those lines, and a touch is what a designed fit means.
2. **Return the two lines when they are the tolerance or more to each side**, for planes and cylinders alike, which changes what a tangent pair gives.

**Cost.** Option 2 is a few lines in `crates/intersect/src/surfaces/clip.rs` and new expected results in the tests of both kinds of pair.

**Source.** P5-14 (`crates/intersect/src/surfaces/cylinder_cylinder.rs`).

## The ellipses of two cylinders are far from the exact curve at a small angle

**What.** `intersect_surfaces` gives two ellipses where the radii differ by less than the tolerance and the axes pass less than the tolerance from each other. They are within the tolerance of both surfaces, but with `a` the angle between the axes and `d` the larger of the two differences, the exact curves of those surfaces are up to about `d / sin a` along the axes from them, and about `sqrt(2 r d) / sin a` near where the ellipses cross, where the exact curves need not cross at all. With a radius of 2 mm, an angle of 1e-3 rad and `d` of 1e-5 mm, that is up to 6 mm. A small patch near a crossing can then get `Empty` where the exact surfaces cross inside it: on those cylinders with `d` of 9e-6 mm, a patch 4 mm tall and 0.005 mm wide gets `Empty` although its corners are from 1.5e-5 mm inside the other cylinder to 4e-6 mm outside it. The P5-11 checker reports such a result as `BranchMissing`.

Close to the limit of what counts as equal radii and meeting axes, such a pair can be refused instead: with the radius difference and the miss both within a hundredth of the tolerance of it, 4 of 40 random pairs with radii of 0.1 to 10 mm and angles of 1e-4 to 3e-2 rad were `ToleranceNotMet`, because the p-curve's bound goes over the tolerance. Where a rim cuts an ellipse it starts sooner, once the radius difference and the miss add up to about the tolerance: the ellipse is then up to half the tolerance from a surface, and its p-curve may be held inside the rim with only the other half.

The fitted curves that P5-15 adds do not take such a refused pair: such a pair is within the tolerance of touching, which the fitted curves refuse too.

**When it matters.** When P5-22 and P5-28 look for the edge that two nearly equal pipes share at a slight bend, and match it to their other faces.

**Options**
1. **Leave it.** Recommended: every point of the ellipses is within the tolerance of both surfaces.
2. **Give such a pair to the general solver** unless the radii and the axes agree to the rounding, which gives up the closed form for real imported pipes.

**Cost.** Option 2 changes which pairs `crates/intersect/src/surfaces/cylinder_cylinder.rs` solves, and needs the general solver for two cylinders (P5-15).

**Source.** P5-14 (`crates/intersect/src/surfaces/cylinder_cylinder.rs`).

## A fitted curve of two cylinders can be far from the exact curve where the surfaces cross flatly

**What.** `intersect_surfaces` holds a fitted curve of two cylinders within a quarter of the linear tolerance `T` of each surface all the way along. Where the surfaces cross at a flat angle, that alone lets a point slide far along them from the exact curve. So the curve is also compared with the exact point halfway between samples, and sampled more closely until it is at most `T / 2` from it there, plus the rounding of the shapes over the sine of the angle between the axes. That is a check at points, not a bound. Where such a curve or its p-curves need more knots or samples than are allowed, `4 T` is asked for, and if that fails too, only the distance to the surfaces is kept. Nothing in the result says which it was.

Measured at the default tolerance on whole cylinders with random seams, as the largest distance from a point of the exact curve to the result:

| Pairs | Thinner radius | Radii apart by | Axes apart by | Worst | Over `T` |
|---|---|---|---|---|---|
| 60, most barely inside | 80 to 400 mm | 0.01 to 5% | 0.01 to 0.1 rad | 0.54 `T` | 0 |
| 60 | 80 to 400 mm | 0.01 to 5% | 0.01 to 0.03 rad | 0.53 `T` | 0 |
| 60 | 80 to 400 mm | 0.01 to 5% | 0.03 to 0.5 rad | 0.50 `T` | 0 |
| 150 | 2 to 80 mm | 0.01 to 5% | 0.01 rad to a right angle | 0.50 `T` | 0 |
| 200, all barely inside | 0.5 to 80 mm | 1 to 300% | 0.01 rad to a right angle | 0.50 `T` | 0 |
| 200 | 0.5 to 80 mm | 1 to 300% | 0.1 rad to a right angle | 0.50 `T` | 0 |
| 60 | 100 mm to 1 m | 0.01 to 300% | 0.1 rad to a right angle | 0.50 `T` | 0 |
| 40 | 400 mm to 3 m | 0.01 to 5% | 0.01 to 0.3 rad | 0.79 `T` | 0 |
| 84 | 1 and 2 m | 0.1 to 300% | 0.6 rad and a right angle | 0.49 `T` | 0 |
| 84 | 5 and 10 m | 0.1 to 300% | 0.6 rad and a right angle | 3.3 `T` | 3 |
| 100 | 1 to 600 mm | 0.1 to 300% | 1e-4 to 1e-2 rad | 37 `T` (0.4 um) | 27 |

"Barely inside" is 1 to 100 `T` at the nearest ruling. In all but the 3 wide pairs and one of the nearly parallel ones of this table the curve was held at the first step. What is left in the nearly parallel pairs is mostly the rounding: it is `64 eps` times the size of the patches over the sine of the angle, and cylinders at 1e-4 rad have to be thousands of times longer than wide for the curves to be whole. None of the 27 has axes 3e-3 rad or more apart.

Other sets found more. Of 40 more nearly parallel pairs, 11 were over `T`, the worst 46 `T`. Thin pairs can miss the first step where rounding is small: the knots and samples allowed run out at about the same place for the closer and the looser fit. Radii of 1.415 and 1.559 mm with axes 2.5e-3 rad apart have been held to `4 T`, 1.8 `T` off, and of 80 pairs with radii of 0.2 to 2.5 mm and axes 1e-3 to 1e-2 rad apart 2 were, the worst 2.3 `T` off.

All of this is at the default tolerance. Of 60 pairs with radii of 0.5 to 50 mm and tolerances of 1e-8 to 1e-6 mm, 5 were over `T`: four by up to 3.8 `T`, and one, radii of 44.466 and 48.219 mm at 1.893 rad with `T` of 3.7e-8 mm, by 176 `T`, held only to the surfaces. A second set of 40 such pairs had none over `T`.

Moving both cylinders fits the curves anew. Of 300 moved pairs with axes 0.01 rad or more apart, all moved with their curves to within 0.5 `T`. Of 56 nearly parallel ones, all but one did to within 0.3 `T`, and one curve moved by 3.3 `T`, where the rounding was over that.

**When it matters.** When the booleans of P5-22 and after find the edge that two faces share by its place, or compare a curve with one found another way, for long pipes of nearly one direction, pipes metres wide with nearly one radius, or at a tolerance finer than the default.

**Options**
1. **Leave it.** Recommended: every point is within the curve's stated error of both surfaces, and where it is far from the exact curve the shapes are only that accurate.
2. **Bound the distance to the exact curve itself,** such as with a certificate of the marching tasks.
3. **Say in the result how closely a curve was held.** It is a new public name.

**Cost.** Option 2 needs the marching tasks. Option 3 is a field of the result.

**Source.** P5-15, part 1 (`crates/intersect/src/surfaces/cylinder_branches.rs`).

## Two cylinders that are almost one surface have poorly placed lines

**What.** Two cylinders with parallel axes and nearly equal radii that are just too far apart to be `Coincident` cross at a very flat angle, so that their two lines move far round the cylinders for a small change of either. The direction between axes only a few tolerances apart is known only to the rounding over that distance, and a line moves by that angle times the radius. Moving both can then move a line by more than the tolerance, through the rounding of the moved origins alone, and the further the wider the cylinders. Measured on two of one radius, 100 mm tall, at the default tolerance, over thousands of motions of up to 10 m along each axis, the worst distance of a line's end from the moved one was:

| Radius | axes 1.1e-5 mm apart | axes 8e-6 mm apart halfway up, parting |
| --- | --- | --- |
| 50 mm | 4.9e-6 mm | 1.2e-5 mm |
| 500 mm | 4.9e-5 mm | 8.3e-5 mm |
| 2000 mm | 2.0e-4 mm | 3.2e-4 mm |
| 10000 mm | 9.8e-4 mm | 1.6e-3 mm |

As for planes, a pair that is one surface only where both patches reach, and neither whole patch is within the tolerance of the other, is not `Coincident`.

**When it matters.** For overlapping cylindrical faces of imported bodies.

**Options**
1. **Leave it.** Recommended: the surfaces are only that accurate.
2. **Measure the gap over the shared region**, with the change the entry for planes above needs.

**Cost.** Option 2 is a clip of the two turns and heights in `crates/intersect/src/surfaces/cylinder_cylinder.rs`.

**Source.** P5-14 (`crates/intersect/src/surfaces/cylinder_cylinder.rs`).

## A patch slit where two cylinders touch can get one curve twice

**What.** Where both lines of a shallow cut of two cylinders of one radius are less than the tolerance `T` from the touching line, the result is that line. A patch that does not hold it keeps the lines of the cut as before. So a turn that is a full one but for a slit narrower than `T`, just where the touching line is, gets two `Transversal` lines less than `T` apart, which the P5-11 checker reports as `DuplicateBranch`.

**When it matters.** Hardly: it takes a thin pipe, a very shallow cut and a slit narrower than the tolerance in just that place.

**Options**
1. **Leave it.** Recommended: both lines are within `T` of both surfaces.
2. **Give only one of the two** where they are less than `T` apart.

**Cost.** Option 2 is a few lines in `crates/intersect/src/surfaces/cylinder_cylinder.rs` and a test.

**Source.** P5-14 (`crates/intersect/src/surfaces/cylinder_cylinder.rs`).

## A rim that grazes a curve of two nearly parallel cylinders can still be refused

**What.** Where a rim or the end of a turn passes a fitted curve of two cylinders at its highest or lowest point, the curve may go past the rim by as much as it is off the exact one, and its p-curve, which is held inside, has only the rest of the tolerance `T`. A curve may be off by `T / 2` and a rounding, `64 eps` times the size of the patches over the sine of the angle between the axes. Where that rounding is about `T` or more there may be no room left, and the pair is `ToleranceNotMet`. Measured with rims from 2 `T` below to 1 `T` above the lowest point of the upper curve, for radii of 1 to 40 mm and the other patch long enough for whole curves:

| Angle between the axes | Refused |
|---|---|
| 15 degrees | 0 of 100 |
| 5, 2, 1 and 0.1 degrees | 0 of 60 each |
| 1e-4 to 3.5e-4 rad (0.006 to 0.02 degrees) | 4 of 70 |

**When it matters.** When a pipe hundreds of metres long is cut to length just where another one's edge on it turns back.

**Options**
1. **Leave it.** Recommended: the error is typed, and the place is known no better than that.
2. **Cut the curve a little inside the rim,** so that its p-curve needs no holding.

**Cost.** Option 2 is a change to how arcs are cut in `crates/intersect/src/surfaces/cylinder_branches.rs`.

**Source.** P5-15, part 1 (`crates/intersect/src/surfaces/cylinder_branches.rs`, `held_fit` in `crates/intersect/src/pcurve.rs`).

## Wide cylinders that barely pass one through the other are refused

**What.** Where the thinner of two cylinders is some metres in radius and only a few tolerances inside the wider on its farthest ruling, a p-curve of a fitted curve needs more than the 10,000 samples that `fit_pcurve` allows, and the pair is `ToleranceNotMet`, after about half a minute in a release build. Measured at the default tolerance:

| Pairs | Refused |
|---|---|
| 40, thinner radius 1 to 10 m, the wider 1.001 to 4 times that, axes 0.3 rad to a right angle, 1 to 5 `T` inside | 9: none of 22 under 6 m, 3 of 9 from 6 to 8 m, 6 of 9 from 8 to 10 m |
| 80, the same ranges | 20: none of 39 under 4 m, 2 of 17 from 4 to 6 m, 9 of 14 from 6 to 8 m, 9 of 10 from 8 to 10 m |
| 60, thinner radius 2 to 10 m, 1 to 100 `T` inside | 6 |

The smallest refused radius was 4943 mm. One such pair: radii 9000 and 12000 mm, axes at right angles and 2999.99998 mm apart, heights -40000 to 40000. For it, asking again with 20,000 or 40,000 samples, or with 1,000 or 2,000 knots, did not help, and took up to three minutes.

**When it matters.** When a large pipe or tank is joined with one that it only just fits inside.

**Options**
1. **Fit `u` and `v` as lengths from the start,** and see how many samples these p-curves then take. Recommended: it is also the first option for the time (below). Not tried.
2. **Make these p-curves here from the known `(u, v)`** of each curve, and bound them with `pcurve_error_bound`.
3. **A tighter bound for a p-curve,** so that fewer samples are needed.

**Cost.** Option 1 is a few lines in `crates/fit/src/pcurve_fit.rs` and new numbers in its tests. The others are more.

**Source.** P5-15, part 1 (`fitted` in `crates/intersect/src/pcurve.rs`, `crates/fit/src/pcurve_fit.rs`).

## Wide cylinders with fitted curves are slow

**What.** Where one cylinder passes right through another, the two curves are fitted, and then each p-curve is fitted to the curve. `fit_pcurve` asks `u`, in radians, and `v`, in millimetres, to one figure, set by `u`, and only where that runs out of knots fits each as the length it covers. Where it runs out of samples instead, `intersection_pcurve` asks again with only the knots it had, so that it goes on to the lengths. So such a pair first spends a fit that fails, and a p-curve of hundreds of knots or more then takes seconds to bound. In a release build, with 5 pairs at a time on a shared machine:

| Pairs | Half take under | The slowest |
|---|---|---|
| 200, thinner radius 0.5 to 80 mm, axes 0.1 rad or more apart | 0.4 s | 6 s |
| 60, 100 mm to 1 m, axes 0.1 rad or more apart | 6 s | 19 s |
| 42 of 1 m, the wider 1.001 to 4 times that | 7 s | 13 s |
| 42 of 2 m, the same | 17 s | 33 s |
| 42 of 5 m, the same | 19 s | 47 s |
| 42 of 10 m, the same | 25 s | 71 s |
| 60, 80 to 400 mm, radii within 5%, axes 0.01 to 0.1 rad apart | 17 s | 32 s |
| 40, 400 mm to 3 m, radii within 5%, axes 0.01 to 0.3 rad apart | 28 s | 88 s |
| 100 nearly parallel, 1 to 600 mm, axes 1e-4 to 1e-2 rad apart | 12 s | 115 s |

None of them is refused; pairs that barely pass one through the other can be (above). With the 1,000 knots that `fit_pcurve` allows by itself and no second request, 5 of the 100 nearly parallel ones were, and curves of the last three kinds of pair were often held so loosely that points were tens to thousands of `T` from the exact curve.

**When it matters.** When a part of a metre or more is drilled or joined with another of its size, in the booleans of P5-22 and after.

**Options**
1. **Fit `u` and `v` as lengths from the start in `fit_pcurve`,** and on a stall as well as for want of knots. Recommended: it saves the fit that fails and takes fewer knots, and the second request in `intersection_pcurve` is then not needed. It changes the figure that five of the tests of `fit` pin, so it is a change of its own.
2. **Make these p-curves here from the known `(u, v)`** of each curve, and bound them with `pcurve_error_bound`.
3. **A tighter bound for a p-curve**, which is where most of the time goes.

**Cost.** Option 1 is a few lines in `crates/fit/src/pcurve_fit.rs` and new numbers in its tests.

**Source.** P5-15, part 1 (`crates/intersect/src/surfaces/cylinder_branches.rs`, `fitted` in `crates/intersect/src/pcurve.rs`, `crates/fit/src/pcurve_fit.rs`).

## Wide crossing cylinders: what is left of the time of a union

**What.** The union of two cylinders that cross at right angles, radii 150k and 80k metres and 1000k metres long, at the default tolerance, took nearly all of its time in comparing every segment of one loop of a face with every segment of another (`loops_cross`; the two loops had 750,375 and 736,317 segments at k = 1, and 65,498 and 65,485 at k = 0.01). That search now goes through a tree of boxes (`crates/kernel/src/locate/pairs.rs`). In a release build, one run each, on a shared machine:

| k | Before | After |
|---|---|---|
| 0.01 | 11 s | 1.8 s |
| 0.05 | 66 s | 5.8 s |
| 0.2 | 264 s | 7.0 s |
| 1 | not done in 480 s | 37 s |

(The last "before" is from the stress test that found this, on another run.) Samples of the runs after put the rest of the time here; the shares are of the whole call:

| Where | k = 0.01 | k = 0.2 | k = 1 |
|---|---|---|---|
| Fitting the p-curves (`fit_pcurve`, see the section above) | 53% | 55% | 81% |
| of that, adding rows in the least squares (`BandedLeastSquares::add_row`) | 27% | 25% | 38% |
| Flattening p-curves to polylines (`segments_of` in `locate.rs`) | 29% | 34% | 14% |

The pair search itself is under 1% of the samples. Flattening is done again each time a face's loops are asked about, and a polyline has about `pi * sqrt(r / T)` segments to a turn.

A search is still quadratic where the boxes of most segments of one loop overlap those of most of the other's, such as two sets of long slanted sides side by side. No such loops have been seen.

**When it matters.** When a part of many metres is drilled or joined with another of its size.

**Options**
1. **Fit `u` and `v` as lengths from the start,** as in the section above. Recommended: it is the larger share.
2. **Keep the polyline of a p-curve** for the length of an operation, so that it is flattened once.
3. **Test arcs and lines of `(u, v)` as they are,** with no polyline.

**Cost.** Option 2 is a cache inside `crates/kernel`, with no change to the API. Option 3 is much more.

**Source.** The stress test of the public boolean, and the change to `loops_cross` that followed it.

## One curve of two wide cylinders that is almost two is slow and can be over the tolerance off

**What.** Where only some rulings of the thinner of two cylinders meet the wider, they meet in one closed curve. If the farthest ruling is only a few tolerances `T` outside the wider, the curve almost runs into itself, and it and its p-curves need many samples. Measured on whole cylinders with random seams at the default tolerance, the wider 1.001 to 4 times the thinner, in a release build with 4 pairs at a time on a shared machine:

| Pairs | Thinner radius | Axes apart by | Refused | Worst distance to the exact curve | Over `T` | Half take under | The slowest |
|---|---|---|---|---|---|---|---|
| 50, any offset | 0.5 to 80 mm | 0.1 rad to a right angle | 0 | 0.50 `T` | 0 | 0.2 s | 3 s |
| 40, almost two curves | 0.5 to 80 mm | 0.1 rad to a right angle | 0 | 0.48 `T` | 0 | 1.2 s | 7 s |
| 25, almost apart | 0.5 to 80 mm | 0.1 rad to a right angle | 0 | 0.14 `T` | 0 | 0.1 s | 0.1 s |
| 25, any offset | 100 mm to 10 m | 0.3 rad to a right angle | 0 | 0.46 `T` | 0 | 5 s | 40 s |
| 20, almost two curves | 100 mm to 10 m | 0.3 rad to a right angle | 0 | 3.2 `T` | 2 | 22 s | 112 s |
| 30, any offset | 1 to 100 mm | 1e-4 to 1e-2 rad | 0 | 0.49 `T` | 0 | 5 s | 33 s |

"Almost" is 1 to 100 `T` from it. All 190 had one curve, measured within `T / 4` of both surfaces. The two over `T` have radii of 2859 and 3200 mm (1.7 `T`) and of 7784 and 8151 mm (3.2 `T`). None is refused, but only 20 wide pairs that are almost two were tried, and wide pairs with two curves that barely pass one through the other can be (above).

**When it matters.** When a large pipe or tank is cut by another of nearly its size, in the booleans of P5-22 and after.

**Options**
1. **Fit `u` and `v` as lengths from the start,** as for two curves (above). Recommended: one change for both.
2. **Leave it.**

**Cost.** That of the entry above.

**Source.** P5-15, part 2 (`crates/intersect/src/surfaces/cylinder_branches.rs`).

## Two cylinders that touch outside their patches are refused

**What.** Two cylinders with neither parallel axes nor ellipses that touch, or are less than the tolerance from it, are `SingularIntersection`. That is judged on the whole cylinders. So a pair is also refused where the touch is outside the patches, though they then meet in nothing, or in arcs whose number is known. The error's `point` lets a caller see that. For axes close to parallel the distance of the axes rounds by more than the tolerance, and `64 eps` times the reach of the patches over the sine of the angle takes its place: about 8.5 tolerances, or 9e-5 mm, for patches that end 300 m out with axes 1e-4 rad apart. Pairs between the tolerance and that from a touch were solved before, with a count of curves that rounding could turn.

**When it matters.** When half a cylinder is met by a pipe that would only touch the missing half, or two short pipes point past each other.

**Options**
1. **Solve what is inside the patches,** when the part of the surfaces nearer than the tolerance to each other about the touch is outside one of them. Recommended when P5-22 meets such a pair: `Empty` for a touch from outside, and the arcs of either course for one from inside.
2. **Leave it to the caller,** who has the point.

**Cost.** Option 1 is a bound on that part from the two radii and the angle, in `crates/intersect/src/surfaces/cylinder_branches.rs`, with tests of its edge.

**Source.** P5-15, part 2 (`touch` in `crates/intersect/src/surfaces/cylinder_branches.rs`).

## The cylinder for a fit across the seam is chosen from samples

**What.** `intersection_pcurve` fits on a cylinder whose `u` is one turn about the curve's path, which it finds from 64 steps in each smooth piece of the curve. A curve that goes half a turn or more between two samples, or over more than a turn in all, can fall outside that turn, and the fit is then an error; the p-curve is never wrong, since its bound is measured. A path within a turn of the largest angle a domain may have (`ParameterRange::MAX_ANGLE`) is `AngleOutOfRange`.

**When it matters.** A spline that winds several times round a cylinder, which no intersection of a plane or a cylinder with a cylinder does.

**Options**
1. **Leave it.** Recommended.
2. **Let `fit_pcurve` choose the turn itself**, without a domain in `u`, as it already follows the angle exactly. It needs an option on `PcurveLimits`.

**Cost.** Option 2 is a change to `fit`'s public API.

**Source.** P5-12 (`crates/intersect/src/pcurve.rs`).

## A fit just further than the tolerance from its cylinder is slow to be refused

**What.** Where there is no closed form, `intersection_pcurve` leaves it to `fit_pcurve` to refuse a curve that is off its surface. A curve that is almost exactly the tolerance away is one of the harder requests `fit_pcurve` documents: a spline at a radius of 247 mm that is 9.87e-6 mm off, against a tolerance of 1e-5 mm, took 13 s in a release build to be refused.

The same limit shows from the other side: a spline that is exactly on its cylinder but cut very steeply can be refused with `FitError::ToleranceNotMet` (`KnotBudget`, 1,000 knots). Of 1,200 random spline ellipses, 3 were refused, two of them exactly on the cylinder, for example a radius of 762 mm at a tilt of 1.498 rad. The refusal is typed, not a wrong answer, and the same cuts as an `Ellipse` were all fitted.

**When it matters.** If P5-13 to P5-15 ask for p-curves of curves that are only barely on their surfaces.

**Options**
1. **Leave it** until a producer shows such a curve. Recommended.
2. **Measure the curve's distance to the surface at samples first**, and refuse without fitting when it is over the tolerance.

**Cost.** Option 2 is a few lines in `crates/intersect/src/pcurve.rs` and a test.

**Source.** P5-12 (`crates/intersect/src/pcurve.rs`).

## A pull request that changes only PROGRESS.md is not checked on the pull request

**What.** `crates/topology/tests/progress_map.rs` checks the progress pictures in `docs/progress/`, the README's status words and the score in docs/PROGRESS.md against the feature table in PROGRESS.md. CI skips the test jobs for a pull request that changes only docs (`docs/` and root Markdown files, except README.md and docs/usage.md), so a pull request that edits only PROGRESS.md or the pictures runs no test. The merge queue's run (`merge_group`) does run the tests, but `dev-protect` requires only `check` and `deny`, so the queue merges without waiting for them. Once `dev gate` (#318) is a required check there, the queue catches the drift, after review rather than before.

**When it matters.** When a pull request changes a row in PROGRESS.md and not the pictures: the reviewer sees a green PR, and until `dev gate` is required, so does the queue.

**Options**
1. **Count docs/PROGRESS.md as code** in the docs-only filter, beside README.md and docs/usage.md. Recommended: one pattern in `.github/workflows/ci.yml`, which is protected, so it needs the owner's OK.
2. **Leave it**, and rely on the merge queue once `dev gate` is required, and on the next code change's run.

**Cost.** Option 1 adds one name to one `grep` in the workflow's `changes` job.

**Source.** The README status section (`crates/topology/tests/progress_map.rs`; `.github/workflows/ci.yml`, the `changes` job).

## A curve that dips less than the tolerance into a surface is one touch, however far apart its two roots are

**What.** `intersect_curve_surface` reports one `Tangent` point where the curve's nearest approach to the surface is less than the tolerance, even if the curve crosses it twice. A line `reach` inside a cylinder of radius `R`, or a circle of radius `R` that passes `reach` over a plane, meets the surface at two points about `2 sqrt(2 R reach)` apart: with `reach` just under the default tolerance, that is 0.09 mm for `R` = 100 mm, 9000 times the tolerance, and 8.9 mm for `R` = 1e6 mm. The curve is within the tolerance of the surface for that whole stretch, and the rule is a distance, as P5-13's are.

**When it matters.** When P5-22 cuts an edge at its roots: two crossings 0.09 mm apart are above the guard band (100 x the tolerance, 0.001 mm, design.md:170), so the edge piece between them would be a legal one, and the merge hides it. P5-23 and P5-28 would classify that piece by its midpoint, which is "on" the surface, and P5-27 drops a ray that passes within the tolerance of a tangent.

**Options**
1. **Keep the distance rule.** Recommended: moving the surface by the tolerance moves each of the two roots by about the stretch between them, so their positions are not known to better than that, and one touch is the honest answer. A tangent contact is a typed error at design.md:363-366, raised at stage 2 of the booleans.
2. **Report a shallow crossing as two `Transversal` roots, and merge only a miss or an exact touch.** P5-22 then cuts the edge at two vertices that the tolerance cannot place, with an arc between them that lies wholly inside the band.

**Cost.** Option 2 replaces the comparison on `reach` in `crates/intersect/src/curve_surface/plane.rs` and `cylinder.rs` with one on the distance between the roots; the boundary tests move with it.

**Source.** P5-16 (PR #322, `crates/intersect/src/curve_surface/plane.rs`, `cylinder.rs`).

## A spline that dips to exactly the tolerance can be judged either way

**What.** A height of exactly the tolerance is outside the band. `intersect_curve_surface` finds the lowest point of a spline over a plane by halving, so it can miss that a dip reaches exactly the tolerance: the lowest point is rounded, or is not a parameter at which the halving measures the height. With weights 1, 4, 1 and a lowest point one tolerance past the plane, the dip is taken to be inside the band at t = 0.25 and past it at t = 0.5. With equal weights and the lowest point at t = 0.3 it is taken to be inside, though `point_at` gives exactly the tolerance there.

**When it matters.** Only where a dip and the tolerance agree to within rounding. design.md's guard band asks for 100 times the tolerance between features that are not coincident.

**Options**
1. **Leave it.** Recommended: moving the plane by one rounding error changes the true answer too.
2. **Find each lowest point and compare its height with an allowance for rounding.** It makes the answer repeatable, but moves the strict comparison.

**Cost.** Option 2 changes `scan` and `is_simple` in `crates/intersect/src/curve_surface/spline.rs`, and the tests at the tolerance.

**Source.** PR #376 (P5-17, part 1).

## A circle that dips exactly the tolerance through a plane can give no point

**What.** `intersect_curve_surface` takes the dip of a circle or an ellipse through a plane for one touch where the swing of its height less the height of its centre is under the tolerance. It keeps the touch only if the point, measured from the plane again, is under the tolerance too. The two are rounded differently: at a dip of exactly the tolerance the first can be under it and the second not, and then the touch is dropped with the two crossings it stood for already left out. Take a tolerance of 2^-10, the plane `z = 8`, and a circle of radius 0.4 in a vertical plane with its seam at its lowest point. With the centre at `z = 8.3990234375` the result is empty; one ulp lower it is two crossings, and one ulp higher one touch. `new_vertices` then accepts two bodies that cross there, where it should answer `GuardBandViolation` or `TangentContact`.

**When it matters.** Only where a dip and the tolerance agree to within rounding. The spline case above is judged one way or the other; this one loses the contact.

**Options**
1. **Judge the touch by the distance of the evaluated point from the plane**, the measure that then keeps it, so that a dip that fails it keeps its two crossings. Recommended.
2. **Leave it.** It takes a dip that equals the tolerance to within rounding, but an empty result is the answer on neither side of it.

**Cost.** Option 1 changes `conic` in `crates/intersect/src/curve_surface/plane.rs`, with tests at the tolerance.

**Source.** P5-22, part 2 (`crates/intersect/src/curve_surface/plane.rs`, `curve_surface.rs`).

## No test on a curve needs the part of a spline's rounding bound that grows with the halvings

**What.** `Height::rounding` in `crates/intersect/src/curve_surface/spline.rs` allows for the rounding of every halving with the term `degree * depth`. The term is argued, not tested on a curve: without it the only test of `intersect` that fails is `a_cylinder_allows_for_the_rounding_of_the_products_too`, which counts the steps of the bound.

**When it matters.** When someone changes the bound. A bound that is too small makes a flat part halve until the budget is spent, and gives `BudgetExceeded`. Tests fail if the whole bound is zero (`a_piece_flat_on_a_tilted_plane_to_rounding_is_one_crossing` among them), and if only the rest of it is missing (`an_end_short_of_the_plane_by_exactly_the_rounding_is_on_it`), but only that count of steps does if only the `degree * depth` term is missing.

**Options**
1. **Search for a curve that needs the term**, of high degree and flat to rounding far from the plane's origin, and add it as a test. Recommended.
2. **Leave it.** The term only stops the halving and never moves the tolerance.

**Cost.** Option 1 is a random search and one test, if such a curve exists.

**Source.** PR #376 (P5-17, part 1).

## A steep spline at large knots gives `BudgetExceeded` with legal input

**What.** `intersect_curve_surface` needs an `f64` parameter at which the spline is less than the tolerance from the plane. Where the spline's height changes by more than twice the tolerance between two neighbouring parameters, there may be none, and the answer is `BudgetExceeded`. Parameters just under 2^20, the largest knot, are 2^-33 apart. A 1 m line straight through the plane over a domain 2^-10 long moves 1.2e-4 mm in one such step, and about 830 of 999 positions of the plane gave the error at the default tolerance of 1e-5 mm. Over a domain 1/32 long there, or over [0, 2^-10], none did.

A very small curve that only touches the plane can give the error too, though a parameter names its touch well. The halving takes the middle of a piece, and the middle parameter is rounded. If the domain is short and far from 0, this moves the curve by more than the solver's allowance for rounding, and the search for the lowest point then halves down to neighbouring parameters. A few such searches use up the steps. Of 20,000 random parabolas 0.01 mm long that touch the plane, 18 gave the error over [1e6, 1e6 + 0.1], and 11 over [1e4, 1e4 + 0.01]. None did over [1e6, 1e6 + 1] or over [0, 0.01], and almost none if they were 0.1 mm long or more (1 of 20,000 in some samples). The counts depend on the sample.

**When it matters.** For an imported spline whose domain is short and far from 0.

**Options**
1. **Leave the first case.** Recommended: no parameter names the point to within the tolerance, so an error is the honest answer. A caller can avoid it with knots that start at 0.
2. **Return the nearest parameter with its distance from the plane**, and let the caller decide. It weakens the promise that every point is within the tolerance.
3. **Move the knots of such curves to start at 0 on import.** The p-curves of the edge must move with them.
4. **For the touch, allow for one step of the parameter in the search for the lowest point**, as at an open end. Recommended if a real curve meets it: a trial gave no error in the same random cases.

**Cost.** Option 2 adds a field to a public type. Option 3 is work in the importer. Option 4 is a few lines in `lowest` in `crates/intersect/src/curve_surface/spline.rs`, and a test.

**Source.** PR #376 (P5-17, part 1), and PR #379 (P5-17, part 2) for the touch.

## A curve and surface point does not say which side the curve enters

**What.** A `Transversal` point of `CurveSurfaceIntersection` says that the curve crosses the surface, not from which side to which. The side is the sign of the curve's tangent against the surface's normal at the point.

**When it matters.** When a caller follows a curve through a body, as a ray or the pieces of an edge: it has to know on which side each stretch is, and can get it by evaluating the tangent and normal itself.

**Options**
1. **Leave it.** Recommended: the information is one dot product from the curve and surface, which `locate_solid.rs` in `kernel` takes for its rays (P5-27), and a field on `CurveSurfacePoint` is a cheap change under `#[non_exhaustive]`.
2. **Add a `side` field** to `CurveSurfacePoint` now.

**Cost.** Option 2 adds one field, set by a setter so that `new` keeps its arguments, and a sign to each solver.

**Source.** P5-16 (PR #322, `crates/intersect/src/curve_surface.rs`).

## Whether a point is in a solid is not answered past a face of another kind, or in a very narrow place

**What.** `locate_in_solid` first asks whether the point is on a face, an edge or a vertex, and then follows up to 24 rays from it. Three cases give an error.
1. A ray is judged only against planes and cylinders, though `intersect_curve_surface` is the only part that has to learn more. If every ray reaches the box around a face on another surface or is in doubt, the answer is `UnsupportedSurface` with that face. A point inside such a body nearly always gets it.
2. If all 24 rays come within the tolerance of an edge, a vertex or a touch, the answer is `BudgetExceeded`. No case is known but bodies made for it, with an edge put on each ray. An edge 10 mm long and 10 mm away blocks about one direction in 7 million at the default tolerance, but the share grows as the point comes nearer: it is about one in 30 for one 10 tolerances away.
3. Where the p-curves at a corner end further from the vertex than its tolerance, which `validate_geometry` accepts, the step between them can cut a part off the face. A point as near the vertex as those ends, and on no vertex or edge, gets `BudgetExceeded`.

**When it matters.** (1) for a boolean with cones, spheres, tori and splines. (2) for a boolean, which gives this error too: it does not try another point of the same group of faces (see the entry on choosing the faces).

**Options**
1. **Take each surface into `Carrier` in `locate_solid.rs`** when the solver of its curves lands. Recommended. A carrier has to be a surface that the ray cannot leave, so for a spline surface it is another rule: the ray is also in doubt near the sides of the patch.
2. **Try more directions**, from a fixed sequence, if a real body blocks all 24.

**Cost.** Option 1: a branch in `Carrier::of` and in `distance_from_carrier` for each surface. Option 2: a longer constant and its tests.

**Source.** P5-27 (`crates/kernel/src/locate_solid.rs`).

## Beside an edge with p-curves off it, "on" and "off" can differ from the face within about the tolerance

**What.** `locate_in_face` places a point against a face's p-curves, which may be up to the edge's tolerance from the edge. So `locate_in_solid` can call a point a little nearer a face than the tolerance inside or outside, or one a little further on it. Tries on prisms with moved edges and p-curves found the first from 0.89 tolerances and the second up to about 1.12. No point was put on the wrong side.

**When it matters.** When P5-28 expects the on or off answer to follow the face's surface exactly beside such an edge.

**Options**
1. **Leave it.** Recommended: it is within the accuracy of the body itself, and no side is wrong.
2. **Judge "on" near an edge against the edge's curve** instead of the p-curve, for points within a few tolerances of it.

**Cost.** Option 2 is a second test in `crates/kernel/src/locate.rs` beside each edge.

**Source.** P5-27 (`crates/kernel/src/locate.rs`).

## Each question about a point in a solid looks at every face

**What.** A `Solid` in `locate_solid.rs` keeps the box around each face, so many points of one body are placed without measuring the faces again. Each point still looks at the box of every face, and so does each ray. `locate_in_face` then walks the boundary of each face that the ray hits, as the entry on many points on one face says. `choose_groups` makes a new `Solid` for each operand each time it is called.

**When it matters.** For a boolean of bodies with thousands of faces that fall into many groups, as it asks about two points for each.

**Options**
1. **Leave it.** Recommended until a measurement shows that it counts: the steps before compare the faces of both bodies too.
2. **Search the boxes with a grid**, as `close_pairs` in `face_pairs.rs` does, so that a ray does not look at each of them.

**Cost.** Option 2 is a walk of the ray through the grid.

**Source.** P5-27 and P5-28 (`crates/kernel/src/locate_solid.rs`).

## A curve in the carrier of a surface is `LiesIn` even off the patch, and one that crosses the carrier off the patch is `Empty`

**What.** "Lies in" is a statement about the carrier, the whole plane or cylinder, as `Coincident` is for two surfaces (decisions PR-314, PR-315); a curve that is wholly in the carrier but off the patch gives `LiesIn`, while the same curve moved to cross the carrier off the patch gives `Empty`. A cheap test of the surface's domain rectangle comes first, and P5-18 owns the test of the trimmed face.

**When it matters.** When P5-27 casts a ray along a surface's carrier but off the face: it drops the ray as a `LiesIn`, though no point of the face is hit.

**Options**
1. **Keep the carrier rule.** Recommended: it matches `Coincident`, and the overlap of the patches is the boolean's to work out, as it does for flat faces on one plane (P5-38) and for walls of one cylinder (P5-39).
2. **Report `Empty` when the curve is off the patch**, which needs a patch test of a whole curve, not a point.

**Cost.** Option 2 adds a test of the curve's extent against the domain rectangle to `finish` in `crates/intersect/src/curve_surface.rs`, and changes what `LiesIn` means.

**Source.** P5-16 (PR #322, `crates/intersect/src/curve_surface.rs`; `crates/geometry/src/surface.rs:22`, where evaluating outside the domain is refused).

## The parameters of a line nearly parallel to a cylinder's axis are known only to about the rounding error over the angle

**What.** For a line at an angle `theta` to the axis of a cylinder, a root's parameter is conditioned like `1 / sin(theta)`: a rounding error of 1e-16 in the distance from the axis moves a root by about 1e-16 / `theta` along the line. At `theta` = 1e-9 that is about 1e-7 mm in the parameter, and the roots themselves move by `tol / theta` for a change of `tol` in the surface: 1e4 mm at the default tolerance.

**When it matters.** For P5-22's vertices on a line that is almost a ruling: the position along the line is poor but the distance from the surface is not, since a point is read back through the curve and checked against the surface to the tolerance.

**Options**
1. **Leave it.** Recommended: it is the conditioning of the problem, not of the method, and the point read back is on the surface to within the tolerance.
2. **Treat a line within a small angle of a ruling as `LiesIn` or a touch**, with an angular tolerance.

**Cost.** Option 2 adds a rule on the angle, a new threshold in `crates/intersect/src/curve_surface/cylinder.rs` and tests at it.

**Source.** P5-16 (PR #322, `crates/intersect/src/curve_surface/cylinder.rs`).

## The roots of a plane that nearly touches a circle are known to about one part in 1e5 of their spread

**What.** The two roots of a circle or an ellipse with a plane are at `phase +- acos(-a / radius)`. Near a touch the argument of `acos` is close to 1, where `acos` loses accuracy: the root parameters are off by about `1e-16 / sin(spread)`, which is 3e-11 rad for a circle of radius 1e6 mm whose plane passes the tolerance (1e-5 mm) over its edge. The point read back from the curve is still within the tolerance of the plane, because the height is flat there.

**When it matters.** If P5-22 ever compares parameters of two roots against each other, or against the parameter of an end, to better than 1e-10 rad near a touch.

**Options**
1. **Leave it.** Recommended: the error in position along the curve is below 1e-4 mm at 1e6 mm radius, and the distance from the plane is exact to rounding.
2. **Use the half-angle form** `2 atan2(sqrt(reach), sqrt(radius + |a|))`, which keeps full relative accuracy for the spread.

**Cost.** Option 2 changes two lines in `crates/intersect/src/curve_surface/plane.rs`, and needs a test at a radius of 1e6 mm with a parameter compared to 1e-12.

**Source.** P5-16 (PR #324, `crates/intersect/src/curve_surface/plane.rs`).

## Circles and ellipses without a closed form are searched, and can be refused

**What.** `intersect_curve_curve` sends two ellipses of a plane, two ellipses of a cylinder of which one keeps within the tolerance of the other's plane, and loops on a cylinder to the search that splines use (`crates/intersect/src/curve_curve/parts.rs`). It halves them until their chords say that they are nearer than the tolerance or not, so two that are large for the tolerance and about the tolerance apart for a long way take more than its million steps and give `IntersectError::BudgetExceeded`. So does a pair so far from the origin that rounding is a sixteenth of the tolerance where they are near.

**When it matters.** Two ellipses of radii 40 m and 20 m that run 15 times 1e-5 mm apart are refused. In a release build the slowest refusal of about 1,100 pairs of nearly equal ellipses took 3.5 s on the development machine, with other work on it.

**Options**
1. **Leave it.** Recommended: design.md asks for 100 times the tolerance between features that are not coincident, and such pairs are within a few of it.
2. **Bound the distance from an ellipse in closed form,** as from a line or a circle, so that a long way needs few halvings.

**Cost.** Option 2 is a bound of its own in `crates/intersect/src/curve_curve/strands.rs`.

**Source.** P5-36, ellipses (PR #492).

## A short stretch across the seam of the curve followed is lost

**What.** The seam of a whole circle or ellipse cuts a stretch so that each range is in one piece, and each piece is judged by itself. A stretch of 1.5 tolerances with the seam of the curve followed in its middle has two pieces shorter than the tolerance, and is reported as a point. With the seam elsewhere it is a stretch.

**When it matters.** For arcs that run together for one to two tolerances, which design.md's guard band keeps out of a model.

**Options**
1. **Judge a stretch by its whole length** before cutting it at the seam. Recommended.
2. **Leave it.**

**Cost.** Option 1 changes `between_ends` in `crates/intersect/src/curve_curve.rs` and the runs in `crates/intersect/src/curve_curve/runs.rs`.

**Source.** Found in P5-36, ellipses (PR #492); the rule is from PR #426.

## Curves off their surface by about the tolerance are judged by samples and bounds

**What.** `intersect_curve_curve` works out how far a curve of the surface gets from a whole line or circle, however narrow the part is where it is furthest. Three things rest on samples:
1. Where two sections of a cylinder are nearest and farthest is looked for among 64 places of a turn, at 64 directions of one, and between the places where their heights agree or turn. Two such places closer together than that are found as one. Where a curve off the surface is nearest a line or a circle is looked for between their crossings and the places where the distance in the surface turns, which are exact, and among 64 places of a turn.
2. The distance of a curve from a line or a circle joins two distances, one in the surface and one out of it. Where their greatest values do not decide, it is looked at in 1,024 parts of the stretch, and can pass the tolerance between two of them by a small part of a thousandth of it.
3. Whether a curve is all within the tolerance of the other's whole line, circle or ellipse, which makes its points touches, is looked at in 64 parts of it and at the peaks among them.

**When it matters.** Only where curves are off their surface by about the tolerance, or where two sections are nearly one. design.md's guard band asks for 100 times the tolerance between features that are not coincident.

**Options**
1. **Leave it.** Recommended: it matters only for curves that are nearly one.
2. **Work out where the distance turns** as the zeros of a trigonometric polynomial.

**Cost.** Option 2 changes `two_ways` and `conics` in `crates/intersect/src/curve_curve/carrier.rs`, and needs tests at the narrowest partings.

**Source.** PR #426, P5-36, part 1 (`crates/intersect/src/curve_curve/carrier.rs`).

## Two curves with a spline that stay about the tolerance apart along a bend are refused

This holds for the pairs of ellipses and of loops that are searched the same way.

**What.** `intersect_curve_curve` halves a pair with a spline until chords of the two curves say that they are nearer than the tolerance or not. Over a bend of radius `r` a chord of length `h` is `h^2 / 8r` off its curve, so the halving stops at about `sqrt(4 r gap)`, where `gap` is how far the distance is from the tolerance. A pair that needs more than about a million steps gives `IntersectError::BudgetExceeded`. Where both are splines and one is a copy of the other, however it was split or its parameter scaled, their control points settle it at once.

**When it matters.** For curves that run beside each other for a long way, neither on each other nor well apart. Measured on a whole circle written as a spline, inside another circle, at the default tolerance of 1e-5 mm:

| Radius | Beside a circle, solved | Beside a circle as a spline, solved |
|---|---|---|
| 100 mm | up to 0.9 of the tolerance apart, and from 1.1 | up to 0.9, and from 1.8 |
| 1 m | up to 0.9, and from 1.5 | up to 0.9, and from 5 times |
| 10 m | up to 0.5, and from 5 times | up to 0.9, and from 50 times |

A refusal takes up to a second in a release build, and up to about six for two splines. Curves that lie on each other up to a knot are not refused for this.

One pair of 300 m splines, a curve and its copy moved by 1.5 times the tolerance, gives `BudgetExceeded` though it has two crossings.

**Options**
1. **Leave it.** Recommended: design.md's guard band asks for 100 times the tolerance between curves that are not one.
2. **Compare the curves at matching places** instead of their chords. What is left then falls as `h^3`, which is some ten times fewer steps.

**Cost.** Option 2 changes `near` in `crates/intersect/src/curve_curve/strands.rs`, with a bound on how the curvature changes, and tests of it.

**Source.** PR #487, P5-36 (`crates/intersect/src/curve_curve/strands.rs`).

## Splines that move or lie so far that rounding counts beside the tolerance are refused

**What.** The points of `intersect_curve_curve` are at `f64` parameters. A spline that runs fast over its parameter, far from 0, can go past another curve between two of them. So a pair with a spline gives `IntersectError::BudgetExceeded` where the two are near each other and rounding is a sixteenth of the tolerance or more: 2^-52 of the parameter times the speed, or 2^-48 of the distance from the origin. The distance from the origin is that of the furthest place of either curve.

Under that limit:
- A distance is that between places at `f64` parameters. Beside an end it can come out a 2,000th of the tolerance too large, so a gap that much under the tolerance can count as over it.
- Two curves that part between two knots by more than a 1,024th of the tolerance, but by no more than 64 such roundings, are refused as well, as they could be one.

**When it matters.** At 1e-5 mm a 10 m spline is refused if it runs over less than 0.036 of the parameter at 10,000, and any curve further than 176 km from the origin. Splines over parameters near 0 or of about their length are far from it.

**Options**
1. **Leave it.** Recommended: such a spline is better given a longer domain.
2. **Search over a parameter that starts at 0 in each piece**, and round only the answer. A point would then still be off by up to half a step.

**Cost.** Option 2 changes how `Track` in `crates/intersect/src/curve_curve/track.rs` evaluates a spline.

**Source.** PR #487, P5-36 (`crates/intersect/src/curve_curve/strands.rs`).

## Two splines tangled inside the tolerance take seconds, or are refused

**What.** `intersect_curve_curve` looks at every piece of a spline against every piece of the other that is near it. If both go to and fro many times inside one tolerance, nearly every pair of pieces is near, and each place where they go on into the next pair is kept. Looking at the stretches between knots counts towards the million steps of the search, so such a pair is solved in seconds or gives `IntersectError::BudgetExceeded`. Measured in a release build:

| Pair | Solved | Refused |
|---|---|---|
| Two cubic splines, the same random control points inside the tolerance, with other ends | 16 points in 1 s, 32 in 6 s | |
| The same with straight sides | 300 points in 10 s | 600 points, after 30 s |
| Straight sides to and fro over one segment | 200 sides in 1 s | 270 sides, after 1.5 s |
| Two splines of degree 9 that share all but their first and last point | 5,500 points in 6 s | 7,000 points, after 8 s |

**When it matters.** Not for the edges of a valid body. A damaged import can have the first three.

**Options**
1. **Leave it.** Recommended: the time is bounded, and design.md's guard band asks for 100 times the tolerance between features that are not coincident.
2. **Take a tangle as one place** where whole stretches of both curves lie in a ball smaller than the tolerance.
3. **Look at fewer places for high degrees**, by comparing control points in `is_one` as the search does. It helps the last row only.

**Cost.** Option 2 changes `strands` in `crates/intersect/src/curve_curve/strands.rs` and how crossings are counted in such a place. Option 3 is small.

**Source.** PR #489, P5-36 (`crates/intersect/src/curve_curve/runs.rs`).

## Splines that run together, but not to rounding, up to a knot have a point and no stretch

**What.** `intersect_curve_curve` lets a knot of a spline bound a stretch only if the curves are one beside it: by rounding alone apart, at more places than two curves of their degrees can meet in. A spline that was fitted to a line for a part of its way, and then leaves it, is one point if the fit is off by more, as a shallow crossing is. A stretch between ends of open curves does not ask for that.

**When it matters.** For a boolean, if a face's edge was fitted along a part of another. P5-38 answers flat faces on one plane, but a spline edge in contact is still `EdgeOnFace`, so no boolean reaches this.

**Options**
1. **Leave it** until a boolean takes spline edges in contact. Recommended: an edge is better split where it leaves the other.
2. **Let a knot bound a stretch at a looser distance.** Two splines that cross at a shallow angle, with knots on both sides of the crossing, then run together, and the crossing is lost.

**Cost.** Option 2 is one comparison in `is_one` in `crates/intersect/src/curve_curve/runs.rs`, and a rule for the crossings.

**Source.** PR #489, P5-36 (`crates/intersect/src/curve_curve/runs.rs`).

## Inside the tolerance some answers for a pair with a spline are not certain

**What.** `intersect_curve_curve` bounds how far apart two curves are from both sides, and counts crossings with exact signs. A few things under the tolerance are not settled that way:

- A spline that bends more tightly than the tolerance can come nearest to one point at two places inside one piece. The place found is then under 1% further than the nearest, so a gap just under the tolerance can count as over it. The point of a crossing inside such a bend can be beside the place where the curves cross, by less than the tolerance.
- A spline a few tolerances in size that turns back in a bend far tighter than the tolerance can have both arms near the other curve. Where the part of one arm ends and that of the other begins is then the end of a piece of the spline, which depends on its knots. So a `Tangent` point can become a stretch, or a stretch a point, if a knot is added beside the bend, though that does not change the curve. In 9,000 random pairs aimed at such bends up to one in 40 did so. Half of those stretches are up to 1.2 times the tolerance long, and a few up to 8 times.
- Curves off the surface to its two sides are nearer in the surface than the tolerance where they part. By how much is looked at in three places of each stretch of two pieces. If one is off by nearly the tolerance on less than a third of such a stretch only, the contact can be wrong.
- Where a curve ends on the other and it is not clear which way it heads through, 64 places of the part are looked at for where it is last a 1,024th of the tolerance to one side. One that weaves through between two of those can have the wrong contact.
- A place in the gap between the ends of a closed spline, where those are under the tolerance apart, is off the curve. Another curve beside it that ends in the gap, at almost the tolerance to one side, can have a point where a circle has a stretch.
- A spline that goes straight back within twice the tolerance of its ends can share a point with its copy and no stretch, because each arm is judged by itself.
- A curve that starts on the end of the other, runs straight on past it for less than the tolerance and only then turns off touches it. Which side it is on until then is up to rounding, so the contact can come out as `Transversal`. In 4,000 random pairs of this kind it did for 15.

**When it matters.** Only inside design.md's guard band, which asks for 100 times the tolerance between features that are not coincident.

**Options**
1. **Leave it.** Recommended: such features are too near each other for a valid body anyway.
2. **Bound the first three by halving,** as the search for near places does.

**Cost.** Option 2 changes `foot` in `crates/intersect/src/curve_curve/track.rs` and `aside_at_edge` and `last_aside` in `crossings.rs` beside it.

**Source.** PR #487, PR #488 and PR #489, P5-36 (`crates/intersect/src/curve_curve/track.rs` and `crossings.rs`).

## The contact of a very shallow meeting can be up to rounding

**What.** `intersect_curve_curve` counts a crossing if both curves reach it or end less than the tolerance short of it. Rounding moves the place where two curves cross by its own size over the angle between them, which 10 m from the origin is more than the default tolerance at angles under about 1e-6 radians. A curve that ends exactly on such a crossing has it or not by rounding, so its point is `Transversal` or `Tangent`, and can change when both curves are moved. In random checks at up to 10 m, with an end on the crossing, the contact changed for up to 12% of the pairs at angles under 1e-6 radians, and for none at larger ones. The number of points and stretches never changed.

Two more cases of the same kind were found in review:
- An arc that only touches, where a circle and an ellipse bend almost alike, at sizes of 2e3 to 7e3 tolerances, can be called `Transversal`. For one such pair, 1 of 5 rigid motions changed the contact.
- Two lines of a cylinder, each slightly off it, 0.71 of the tolerance apart, at 1.5e-5 radians and one ending on the crossing, changed contact when one line's parameter was reversed.

**When it matters.** For two edges that are meant to be one but are not quite, and end on each other. At 1e-6 radians two edges 1 m long are 100 times the tolerance apart at the far end, which is where design.md's guard band starts.

**Options**
1. **Leave it.** Recommended: the input is at or inside the guard band.
2. **Count the crossing for an end that is beside it**: one with the other curve less than a 1,024th of the tolerance to its side all the way from the crossing.

**Cost.** Option 2 changes `candidates` in `crates/intersect/src/curve_curve.rs`, and `Meeting` has to give the distance in the surface between two parameters.

**Source.** PR #426, P5-36, part 1 (`crates/intersect/src/curve_curve.rs`).

## Places at the two sides of a narrow gap in an arc can be one point

**What.** `intersect_curve_curve` joins two places on the followed curve into one point if they are less than the tolerance apart, or if the curve between them stays that near the other's whole circle or ellipse and its middle is that near the other curve itself. Where the other curve is nearly a whole turn and its two ends are between one and three tolerances apart, places at the two ends can be joined across the gap, although the followed curve is up to one and a half tolerances from both ends somewhere in it.

**When it matters.** For an arc whose own ends are within three tolerances of each other and not closed. design.md's guard band asks for 100 times the tolerance between such features.

**Options**
1. **Leave it.** Recommended: the input is inside the guard band.
2. **Look at the whole gap**: ask that the place in it furthest from both ends is near one of them.

**Cost.** Option 2 is a few lines in `assemble` in `crates/intersect/src/curve_curve.rs`, and a test at a gap just over twice the tolerance.

**Source.** PR #426, P5-36, part 1 (`crates/intersect/src/curve_curve.rs`).

## Two sections of a cylinder take milliseconds to meet

**What.** `intersect_curve_curve` on two ellipses of a cylinder samples each curve and closes in on the turns of the samples, with a nearest-point search on the other ellipse at every step, which iterates in its turn. Random pairs took about 5 ms each in a release build, and up to 170 ms has been seen on a busy machine.

**When it matters.** Where a body has many such pairs to try, as a Boolean of many cylinders would.

**Options**
1. **Leave it** until a Boolean is timed. Recommended: nothing calls it in bulk yet.
2. **Reject pairs early** that cannot come near, from their boxes or the gap between their planes.
3. **Work out the distance between two sections along the cylinder** in closed form in place of the search.

**Cost.** Option 2 is small; option 3 rewrites the two ellipses' branch in `crates/intersect/src/curve_curve/carrier.rs` and its tests.

**Source.** PR #426, P5-36, part 1 (`crates/intersect/src/curve_curve/carrier.rs`).

## A circle or an ellipse that bends more tightly than twice the tolerance can give an error for its meetings

**What.** A point near such a curve may have no single nearest point on it. `intersect_curve_curve` then returns `IntersectError::Geometry` with `AmbiguousNearest`, or, for two sections of a cylinder, can give two points for one part where they are near.

**When it matters.** For a curve about as small as the tolerance, such as a circle of radius 0.01 mm at a tolerance of 0.008 mm, and for a section of a cylinder of radius `r` that rises by more than `r` over twice the tolerance for each unit across, such as 50 at a radius of 0.1 mm and a tolerance of 0.001 mm. At the default tolerance no such curve is a real feature.

**Options**
1. **Leave it.** Recommended: the input is degenerate.
2. **Take any of the nearest points**, whose distance is the same, and treat a curve all within the tolerance of a point as one.

**Cost.** Option 2 is a rule for such curves in `near` in `crates/intersect/src/curve_curve.rs` and `apart` in `crates/intersect/src/curve_curve/carrier.rs`, and tests at it.

**Source.** PR #426, P5-36, part 1 (`crates/intersect/src/curve_curve.rs`).

## A spline edge that is a circle gives no foot at its centre, and a spline face's flattening bound is coarse

**What.** `locate_in_face` places a point on faces on a `NurbsSurface` and with edges on a `NurbsCurve` (PR #340), with the nearest points of PR #338 and #339. Three limits remain.
1. Where a spline edge's nearest point is ambiguous (two feet more than the tolerance apart, whose distances differ by the tolerance or less), the edge is halved up to six times and the nearer foot of the pieces is used, which settles a point on the axis of symmetry of an arc. A tie that survives is returned as `LocateError::Geometry(AmbiguousNearest)`: the centre of a spline circle, where every point is as near. The centre of an analytic `Circle` is not an error (its start is used). A piece of a rational spline can also give `Geometry(Overflow)` from `NurbsCurve::nearest_point`, as for a point on the axis of a spline cylinder, whose edges are spline circles. That is not a number too large: a piece whose ends are within the tolerance of each other is taken as closed, and then neither end need be a foot. It also happens for a point well clear of a short arc from which every point of a piece is as near to within the tolerance: 15 mm from the face, on a spline torus patch with tube radius 100 mm whose arc is 57 mm long, at a tolerance of 1 mm (freeze checks for release 0.7.0).
2. The speed that scales the flattening of a curved p-curve is a bound from the control net (the longest step of the derivative's control points, with the weights' range for a rational surface), not the largest speed. On a rational surface with weights far apart it can be several times too high, so the polyline is finer than needed, never coarser.
3. A foot on the seam of a closed spline direction is at the start of the domain (PR #339), as for the analytic surfaces.

**When it matters.** (1) For a face on a spline cylinder, cone or sphere asked about a point on the axis, and for a boolean where a curved edge of one operand goes through the centre of a spline circle of the other: the search for where edges pass asks for a foot at each sample, so `new_vertices` gives the same error (P5-22); (2) for rational surfaces with a large range of weights and curved p-curves, where it costs time; (3) for a caller that reads the foot, which none can today.

**Options**
1. **Leave it** until a body shows one of these. Recommended: the point on a spline circle's axis is rare, and an error says so.
2. **Take a tied circle's centre as a foot**, by testing whether the spline is a circle (all pieces equidistant from one point) and using its start, as for `Circle`. Cheap, but a new special case in `locate_spline.rs`.
3. **Return the tied feet from `nearest_point`**, so that any foot can serve: a new result shape in `nurbs` (public, so GP's call).
4. **Bound the speed by the surface's own derivatives per Bezier piece** instead of the whole net, for a tighter flattening.

**Cost.** Option 2: one function and a test at a spline circle's centre. Option 3: a public type in `geometry` and `nurbs`. Option 4: a per-piece loop in `speed`, in `crates/kernel/src/locate_spline.rs`.

**Source.** P5-18 (PR #340, `crates/kernel/src/locate.rs`, `crates/kernel/src/locate_spline.rs`); PR #338 and #339 for the nearest points.

## Nearest point on a spline surface can miss a narrow minimum and costs a grid per cell

**What.** `NurbsSurface::nearest_point` samples the distance on `3 * (degree + 1)` steps per parameter in every knot-span cell and descends from each sampled local minimum. There is no pruning by the control-point hull, so the cost grows with the number of cells and with the degree, whether or not the point is near them. A minimum narrower than one sample step, such as the tip of a sharp dent that a far point faces, is not seeded and is missed. In the freeze checks for release 0.7.0, 86 of 207,990 points on 2,311 random surfaces got a foot too far away, 76 of them on free-form rational surfaces. 13 of the 86 were on the surface itself. In the 5 traced, the right foot was never among the feet found. Four of those were on surfaces whose largest weight is about 600 to 3,300 times the smallest (0.65 mm away instead of 0, on a surface about 100 mm in size), and one was on a surface without weights whose knot spans differ in width by more than ten times (0.44 mm away, on one about 1 mm in size). A direction is taken as closed if its two edges agree within the linear tolerance at the knots and the middles of the spans of the other parameter; a surface that touches itself there by chance only at those samples is taken as closed. At a corner of two closed directions the foot is checked across each seam separately, not across the diagonal.

**When it matters.** For surfaces with many spans or high degree (the cost), for a point near a feature narrower than a sample step or on a surface with weights far apart (a missed foot, hence a wrong nearest), and for a point whose nearest foot is a pole or a collapsed side, which answers `UndefinedNormal` although the foot is well defined.

**Options**
1. **Leave it** until a body shows one of these. Recommended: the kernel's spline faces are few, and a miss needs a feature narrower than a sample step, or weights or spans of very different size.
2. **Prune cells by their control-point hull**: skip a cell whose hull is farther from `p` than the best foot so far, and order cells by that distance. Cuts the cost to the cells near `p`.
3. **Seed from the Bezier hull's minima** and refine, or raise the samples per cell near high curvature, for the missed minima.
4. **Return a pole or collapsed-side foot** as a foot, by the limit of the normal, instead of `UndefinedNormal`.

**Cost.** Option 2: one distance bound per cell and a sort, in `nearest_point_surface.rs`. Option 3: a sample count that follows the curvature, same file. Option 4: a new result shape or error (public, so GP-only).

**Source.** PR #339, `crates/nurbs/src/nearest_point_surface.rs`; the measured misses are from PR #366.

## Nearest point on a spline surface can lose a foot on a knot line where the parameter's rounding is large

**What.** `NurbsSurface::nearest_point` keeps a foot on a knot line only if the distance does not fall on the other side, with an allowance for the rounding of the coordinates (PR #366). It does not allow for the rounding of the parameters. One float of the knot's parameter times the speed of the surface is a length, and where that is more than the allowance, both cells can refuse the foot. If no other foot is found, the answer is `Overflow`, although no number is too large; if a farther one is, that would be the answer (not seen). In the freeze checks for release 0.7.0 this gave `Overflow` at 7 of 207,990 points. Three were traced: a free-form surface whose `u` domain starts at 10,000 and is 1 wide, one whose `u` domain starts at 100 and is 1 wide, and a surface of revolution whose `u` domain starts at -1 and is 0.001 wide.

**When it matters.** For a point whose foot is on a knot line of a surface whose parameters are large compared with the width of the domain, as an imported file may have.

**Options**
1. **Leave it** until a body shows it. Recommended: it is rare, it is an error and not a wrong answer in every case seen, and a caller may avoid it by a domain that starts at 0.
2. **Add the parameter's rounding to the allowance**: the speed times one float of the parameter. Such a foot is only used where no sure one is as near, so a wider allowance cannot disturb a sure answer that is as near. Tried with four floats: the three traced points are then right. The effect on other points was not measured.
3. **Move the parameters to start at 0 and be 1 wide** inside the search, and move the answer back. The knots are then rounded once more. Not tried.

**Cost.** Option 2: one term in `accept`, in `crates/nurbs/src/nearest_point_surface.rs`, and a test on a domain far from 0.

**Source.** PR #366, from the freeze checks for release 0.7.0.

## Nearest point on a spline curve can miss a minimum closer to another than one sample step

**What.** `NurbsCurve::nearest_point` samples the sign of the derivative of the squared distance at `8 * (degree + 1)` equal steps of each knot span and polishes each sign change. Two local minima of the distance inside one step leave no sign change between them, so the pair is missed. The answer is then a farther foot, by an amount that grows with how far apart the two were. Where every point of a spline arc is as near, as at the centre of a spline circle, the result is `AmbiguousNearest` only if the scan finds two minima. A curve is taken as closed when its ends are within the linear tolerance, and then its seam counts as one place; the end's foot can then be up to the tolerance farther than the true one.

**When it matters.** For a point near the centre of curvature of a tightly curved span (the pair of feet that meet at an evolute cusp, as for the ellipse in the entry on P5-4), or on a span whose control polygon oscillates many times.

**Options**
1. **Leave it** until a caller meets it. Recommended: the step density was chosen with an oracle on degrees 1 to 7, and a miss costs a distance that is already near-equal.
2. **Subdivide each span into Bezier pieces and bound the roots of `g` on each by its control polygon** (a Bezier clipping or Descartes sign count), which certifies the count of minima. A contained change in `crates/nurbs/src/nearest_point.rs`.
3. **Raise the sample count** with the span's control-polygon length over its chord. Cheap, but still not certified.

**Cost.** Option 2 adds a root bound with its own tests at the bound; option 3 is one constant and a test.

**Source.** PR #338 (`crates/nurbs/src/nearest_point.rs`).

## A curved p-curve is flattened by sampling, with no certified bound

**What.** For a curved p-curve, `locate_in_face` keeps halving a piece until its quarter, middle and three-quarter points are within half the tolerance (in space, scaled to `(u, v)`) of the chord, or 24 halvings. A bump between samples is missed, and a piece that needs more than 2^24 steps is cut short. Straight p-curves are exact and are not sampled.

**When it matters.** For a spline p-curve with a feature narrower than a quarter of a piece, within the tolerance of a point the caller asks about. A circle or an ellipse is smooth enough that its sag is the sampled one.

**Options**
1. **Leave it.** Recommended until splines have a nearest point (see the entry above): such a face cannot be asked about yet.
2. **Bound the sag from the curve's second derivative** (a Bézier piece's control polygon, a circle's closed form), as S8b bounds its quadrature, and refine until the bound is met.

**Cost.** Option 2 adds a bound per curve type in `geometry` and `nurbs`, and tests at the bound.

**Source.** P5-18 (PR #335, `crates/kernel/src/locate.rs`).

## Asking about many points on one face walks its boundary each time

**What.** `locate_in_face` measures every vertex and edge of the face, and flattens its p-curves, on every call.

**When it matters.** When a boolean classifies thousands of points against one face (P5-19, P5-24).

**Options**
1. **A prepared face**: a value made once from `(body, face, tolerance)` that holds the flattened segments and the edge list, with the same `locate` method. Recommended once a caller shows the cost.
2. **A bounding box test first**, which skips the far edges only.

**Cost.** Option 1 adds a public type; the free function stays as the one-point case.

**Source.** P5-18 (PR #335, `crates/kernel/src/locate.rs`).

## A loop that winds round a periodic surface is not closed when a point is placed

**What.** `locate_in_face` closes each corner of a loop in `(u, v)`, but not where the loop comes back to its start after a turn, such as a ring round a tube with no seam edge. It tells the two apart by a step longer than half the surface's domain in `u` or `v`. Such a ring is counted by its own crossings. That is right for a band between two rings of constant `u`, except within rounding of the `v` where a ring starts, and wrong for rings of constant `v`, which the ray never crosses.

**When it matters.** For a body that `validate_geometry` refuses with `PcurvesApart`, since it wants a seam there. Also for a valid face on a surface whose domain is narrower than two tolerances: a gap at a corner that `validate_geometry` accepts can then be longer than half the domain, is taken for a turn, and a point level with it can be placed on the wrong side. At the default tolerance that is a domain about 2e-6 wide.

**Options**
1. **Leave it.** Recommended: outside that narrow case a valid body has a seam, and its loops close.
2. **Take a step for a turn only where it is longer than the tolerance in space**, and never on a `Plane`, which settles the narrow domain.
3. **Refuse such a loop** with a new `LocateError`, once a caller asks about bodies it has not checked.

**Cost.** Option 2 is a few lines in `winds`; option 3 is one variant and a few lines in `crates/kernel/src/locate.rs`.

**Source.** The fix for finding FP-1 of the release 0.7.0 freeze checks (`crates/kernel/src/locate.rs`, `winds`).

## The boolean's size check measures vertices, and its guard band looks at vertices of one operand

**What.** `check_operands` takes the model's size from the box around every vertex of both operands, and the longest side of it. A curved face or edge can reach past its vertices (a cylinder bulges beyond the box of its end vertices), and such a body can be larger than the check says. The guard band is checked between the vertices within each operand, as Q3 asks, and not between an edge and a vertex, two edges, a face and a vertex, or the two operands: those are met where the operation finds them close, in P5-22 to P5-43. An operand with a cavity is refused, but as `InvalidOperandCause::Invalid`, since `validate_geometry` calls the cavity's wall inside out (S9). `VoidOperand`, which names it for what it is, is P5-48's.

**When it matters.** A body whose faces extend past its vertices by a large share of 1e11 tolerances, or an operand whose vertex is within 100 tolerances of the other operand's face, passes here and fails or goes wrong later.

**Options**
1. **Leave it until the stages that meet two features.** Recommended: the size limit is a guard against rounding in coordinates, which are the vertices, and the later stages name the exact pair they find too close.
2. **Take the extent from a bound on every edge and face** (the curve's and surface's own box), and add the pairs of features that the grid in `validate` could find. It costs a bounding box on `Curve` and `Surface` that tolerates the face's domain, and a search over edges and faces.

**Cost.** Option 2 adds `bounds` to the two geometry traits (a breaking change to a released trait) and changes `check_size` and `check_guard_band` in `crates/kernel/src/operands.rs`.

**Source.** PR #333 (`crates/kernel/src/operands.rs`).

## New vertices: what is refused more than need be, or not looked for

**What.** Six limits of `new_vertices`, the step of a boolean that finds where the edges of one operand meet the faces of the other.
- Only vertices are held to the guard band. An edge that passes a face or an edge, or a vertex that stands over a face, at the tolerance or more and at most 100 tolerances away gives no point and no error. Under the tolerance each of these gives a point or a fault, with three exceptions: the two limits below on the sampled search and on a crossing inside a face, and a second place where the same two edges pass within the guard band of where they cross, which is taken for the same one. That band is 100 times the widest of the session's tolerance and the two edges' stored ones, so up to 1000 session tolerances. An edge is met with its own tolerance, so a vertex that only its larger stored tolerance would put on a face or on an edge gives no point either.
- A curved edge that shares a stretch with a face is `EdgeOnFace`, unless it is a circle or an ellipse in a flat face or a circle judged as a contact with a circle edge of the other body, and so are faces on one surface that overlap, unless they are planes or walls of one cylinder. They are `CoincidentFaces` by their meaning. A straight one is judged as a contact (see "Contacts along edges"). An edge that only touches the face at points goes on, but not every such contact: see "Edges in a face that only touch it: what is still refused".
- A touch at an end of an edge is told from a mere stop by the slope there: at most 1/100 of a radian counts. A circle of radius under about 0.4 mm (at the default tolerance) that comes within the tolerance of a face at its seam, without quite touching it there, has a steeper slope and is taken as stopping.
- Two edges that cross less than the tolerance apart can still be refused, as `GuardBandViolation` or `AmbiguousVertices`. Each edge may cross a face of the other within the tolerance of the other edge, and where the faces are narrow or lean the two crossings are more than the tolerance apart.
- The search for where two curves pass looks at a curve that turns in parts: at least 64, and 8 for each control point of a spline. A part of a circle is about a tenth of its radius, 10 mm on a radius of 100 mm. Of two places closer together than about two and a quarter parts, which is a fifth of the radius, the search can find only one, and where that is the one at the tolerance or more, the one under it gives no point.
- A crossing inside a face can be missing. The intersector gives one point for a stretch of an edge that stays within the tolerance of a plane or a cylinder. If that point is off the trimmed face it is dropped, and with it a crossing further along the stretch, on the face. The edge passes the face's boundary on the way and has a vertex there, and none where it crosses. At a tolerance of 2^-10, the rim of a drum of radius 64 that dips half a tolerance under the top of a cube, 5 tolerances past its edge, crosses the top face 118 tolerances inside it; with its lowest point over the face it is `TangentContact`. So does a straight edge that has an end outside the face, within the tolerance of its plane, and crosses the plane inside it further along that stretch. The point need not be off the face by more than rounding. The intersector can measure an end that stands exactly a tolerance past a plane as a hair under it, and gives that end in place of the crossing; `meet` then asks `locate_in_face`, which can measure the same point as a hair over, `Outside`, and drops it. So the corner of a cube exactly a tolerance past a face is accepted as no contact in a few turned copies of a hundred.

**When it matters.** The first, where the boolean is to refuse every near miss inside the guard band: the corpus of P5-20 asks for `GuardBandViolation` for two cylinders side by side in it, and this step gives it only where vertices or points of the two come that near. The second, for a caller who reads which fault it was. The third, for very small round features resting on a face. The fourth, for bodies that meet edge over edge within the tolerance and not exactly. The fifth, for an edge that nears another twice within a few parts. The sixth, for P5-23: it cuts the curve of two faces at these vertices and takes an end with no vertex for an internal fault, and the curve from the vertex on the face's edge to the lost crossing has such an end (see "New arcs" below).

**Options**
1. **Leave the first five until P5-41.** Recommended: it takes them up with the machinery they need. P5-36 intersects curve with curve, which finds where two edges pass without sampling and tells one contact from two.
2. **Tell coincident faces apart here**, by comparing the surfaces of the two faces at the edge.
3. **For the sixth, take the crossings of a stretch where its point is off the face.** `intersect` then has to give them with the point, as the first option of "A touch that is off the patch is dropped with the crossings it stands for" does. Recommended before the first public boolean: `new_arcs` is the first step that needs them.

**Cost.** Option 2 adds a comparison of surfaces, which a boolean has for cylinders (`walls_are_one`). Option 3 changes `crates/intersect/src/curve_surface.rs`, its solvers and `meet`, with tests at the tolerance.

**Source.** P5-22 (`crates/kernel/src/new_vertices.rs`, `new_vertices/approach.rs`).

## New arcs: what is refused, or can be missed

**What.** Five limits of `new_arcs`, the step of a boolean that cuts the curve of each pair of faces at the new vertices.
- A vertex that is missing, as at a crossing that `new_vertices` loses, is found where a piece that it leaves has its midpoint inside both faces, or where an odd number of arcs then ends at another vertex. A piece whose midpoint is outside is dropped although part of it may be inside; if that leaves every vertex with an even number of arcs, or the curve is closed with no vertex or one, nothing notices.
- A piece with an end that has no vertex, and its midpoint on a boundary, is dropped as the stub that a patch leaves past its face, unless one of nine places along it is inside both faces. A real arc that is inside only between those places is dropped with it.
- A vertex is on a curve only strictly within its tolerance, or that of an edge it is on. Where two surfaces cross at an angle `a`, a point within `T` of both can be `T / sin a` from their curve, which is more than `T` at every angle but a right one. Valid bodies are then refused. It also happens at a plain crossing far from every vertex of the operands (measured below the options). At the default tolerance it is seen with a face that passes within `T` of the seam vertex of a drum, at slopes to its cap from 1 to 89 degrees. The share of the placements that the earlier steps accept and this one refuses depends on where they are: about a third in a sweep of faces placed within `5T` of that vertex, about two thirds in one of faces within `2T` of it that cut at least `3T` deep and slope to both the cap and the side, and nearly all when the face was aimed to lean both ways within `T` of it. In these sweeps each refusal was a typed error, and no accepted result was wrong by more than a few `T`.
- Two cylinders that `intersect_surfaces` does not solve are refused as soon as their face boxes overlap, although the faces may not meet.
- A contact at a point alone is not looked for: an isolated point of the two surfaces is not judged.

**When it matters.** The first and second, for bodies that graze each other. The third, for a face of one body that passes about the tolerance from a vertex of the other, and for faces of which two cross at a small angle, anywhere: the vertex where an edge of one body meets a face of the other is computed only to about the tolerance, and at a small angle that is many tolerances from the curve. The fourth, for bodies with two cylinders side by side, or crossing where `intersect_surfaces` does not solve them. The fifth, for two cylinders with skew axes that touch, which are refused today for the fourth.

**Options for the third limit**
1. **Cut a curve at a vertex up to `reach / sin a` from it,** with `reach` the tolerance that `Pair::cuts` uses now and `a` the angle at which the two surfaces cross there, capped at the growth limit, and store the distance as the arc's tolerance through `Cut::needs`. It needs a rule so that where two curves of a pair run close, as in a shallow cut, a vertex does not cut the other one. Recommended.
2. **Cut a curve at a vertex that is within `T` of both surfaces,** and store the distance on the arc. It needs the same rule.
3. **Leave it.** The call is refused with a typed error. Where a result is built from several bodies, the caller can combine them in another order.

**Options for the first and second**
1. **Give the lost crossings with the point in `intersect`.** Recommended: it removes the known source of a lost vertex. P5-15 has since narrowed the fourth limit to cylinders that touch or are thinner than the tolerance.
2. **Sample each piece at several points and refuse one that is partly inside.** It finds more lost vertices, but not all.

**Cost.** For the third limit, options 1 and 2 change `Pair::cuts` in `new_arcs` and ADR 0410's rule for what a new edge stores. For the first and second, option 1 is the third option of the entry above, and option 2 is a few lines and a walk of both boundaries for each sample.

**Measured, for the third limit.** Three cylinders built with `test_bodies::cylinder(r, h, ..)` at the default tolerance of 1e-5 mm, each given by its radius, height, foot and axis:

| | r | h | foot | axis |
|---|---|---|---|---|
| a | 2.085 | 6.906 | (0.727, -0.603, 2.889) | (-0.528, -0.189, -0.828) |
| b | 2.402 | 1.376 | (-0.082, -0.513, 0.107) | (-0.132, 0.959, -0.250) |
| c | 2.361 | 4.970 | (3.466, -1.490, -2.149) | (-0.807, 0.327, 0.491) |

Their walls cross at 78.7 degrees (a and b), 74.1 (a and c) and 10.1 (b and c). The vertex where the fitted edge of a and b meets c is 1.2e-6 mm off wall a and 2.0e-6 off wall b, well within the tolerance, but 1.17e-5 from the curve of b and c (2.05e-6 / sin 10.1 degrees), so it does not cut that curve. It is more than 0.7 mm from every vertex of a, b and c, with the side direction of each cylinder's frame taken from x, y or z alike. When a and b are combined first, every operation with c is refused with `BooleanFault::Unsolved`: `OddVertex` after the union and `b - a`, `EndWithoutVertex` after the intersection and `a - b`. When a and c, or b and c, are combined first and the third is the second operand, all nine pairs of operations work, and the two unions of all three agree on a volume of 159.51651 mm3 (the last digits depend on where the seams are). (As the first operand, `a - (b - c)` is refused with `VoidResult`, a separate limit.)

**Source.** P5-23 (`crates/kernel/src/new_arcs.rs`).

## Nearest point on a cone does not search past the apex

**What.** `Cone::nearest_point` takes the angle nearest to `p` and then the nearest height on that generator. A `Cone` may start its `v` domain past the apex by up to the linear tolerance, where the radius is slightly negative and the surface there is the other side of the apex. That sliver is on the opposite generator, at the angle a half turn away, and is not searched.

**When it matters.** For a point within about the tolerance of the apex of a cone whose domain starts past it. The distance returned is then at most the tolerance more than the nearest.

**Options**
1. **Leave it.** Recommended: the error is inside the tolerance, and the sliver exists to let an apex found by division be accepted.
2. **Also try the angle a half turn away when the domain starts past the apex**, and keep the nearer of the two.

**Cost.** Option 2 is a second candidate in `Cone::nearest_point` in `nearest_point.rs`, with a test whose cone starts a fraction of the tolerance past its apex.

**Source.** PR #336 (`crates/geometry/src/nearest_point.rs`, `Cone::nearest_point`).

## Two hard cases of P5-20 are not in the corpus: a cylinder fitting a box, and a vertex on an edge

**What.** The plan's text for P5-20 does not settle the answer for two cases, so the corpus leaves them out. A cylinder that fits a box exactly (a void touching the walls) has a curved face tangent to planar faces along lines, and the plan does not say whether the result is a fault or a body. A true vertex-on-edge case cannot be made from axis-aligned boxes, which meet only corner to corner or edge to edge; it needs a vertex of one operand on an edge of the other, as a rotated or wedge-shaped operand gives.

**When it matters.** When P5-41 or P5-43 decide how tangent and incident features are found (P5-22 and P5-38 are done without these cases): a boolean that is wrong for these two meets would pass the corpus.

**Options**
1. **Ask for the answer, then add both.** Recommended: the owner states the expected result of each (fault or body, and the volume), and the cases go into `crates/kernel/tests/hard_cases.rs` with the same three operations as the others. The vertex-on-edge case needs a wedge or a rotated box, built with `test-bodies`.
2. **Take the closed form as the answer** (volume of the box less the cylinder; a non-manifold union at the vertex) and add them now. This fixes an answer the plan has not given.

**Cost.** Option 1 is two cases and their expected outcomes; no library code changes.

**Source.** PR #334 (`crates/kernel/tests/hard_cases.rs`).

## A stationary point of higher order on a conic's distance from an axis is located only to about the cube root of the rounding

**What.** The roots of a circle or an ellipse with a cylinder are bisected between the stationary points of its distance from the axis, and those are the sign changes of a trigonometric polynomial of degree 2, found through a quartic. At a simple zero the angle is exact to rounding; at a zero of order three (a flat top, such as an ellipse `(-5 + 4 cos t, 6 sin t)` about the axis at its farthest point) it is only known to about 1e-5 rad, and a zero of order two (which does not change sign) is not a stationary point at all. A touch there is reported at that angle: the point read back from the curve is within the tolerance of the cylinder, because the distance is flat.

**When it matters.** If P5-22 compares the parameter of such a touch against another parameter to better than 1e-5 rad.

**Options**
1. **Leave it.** Recommended: the distance from the cylinder at the reported point is exact to rounding, and a zero of order three needs a conic built for it.
2. **Polish each stationary angle** by a few Newton steps on the derivative of the squared distance, which restores the accuracy at a simple zero and gains a little at a multiple one.

**Cost.** Option 2 is a loop of about ten lines in `crates/intersect/src/curve_surface/trig.rs`, and a test with a flat top compared to 1e-9.

**Source.** P5-16 (PR #353, `crates/intersect/src/curve_surface/trig.rs`, `cylinder.rs`).

## Stationary points of a conic's distance from an axis that nearly merge are counted only up to rounding

**What.** The stationary points are the sign changes of a quartic, found between those of its slope. When two or three of them are within about the square or cube root of the rounding of each other (1e-8 or 1e-5 rad), rounding decides whether a pair of them is found. A pair can be missed or made up, but never one alone: a value of exactly zero has no sign and is passed over, so the changes that are left still alternate and a single peak or dip is always kept. A missed pair leaves a stretch where the distance turns back by about 1e-16 of its size, so two roots can be missed only if they are part of one stretch within the tolerance, which is reported as one touch or one crossing in any case. An earlier version dropped the sign change at an exact zero, and with it both crossings of an ellipse with a flat peak well away from the cylinder.

**When it matters.** Not while a model's size is within the dynamic range (1e11 times the tolerance, design.md); it is a limit of the method, recorded so that a future change of method knows it.

**Options**
1. **Leave it.** Recommended: `crates/intersect/tests/curve_conic_cylinder_flat.rs` compares flat peaks, osculating cylinders and ellipses that hug the cylinder with a sampler.
2. **Sturm sequences** over the quartic. They count the roots of the rounded coefficients, so a nearly merged pair is still decided by rounding.

**Cost.** Option 2 is about forty lines in `crates/intersect/src/curve_surface/trig.rs`.

**Source.** P5-16 (PR #353, `crates/intersect/src/curve_surface/trig.rs`, `cylinder.rs`).

## A curve and a surface beyond the dynamic range lose points without an error

**What.** `intersect_curve_surface` does not check sizes. A root is dropped if its point, evaluated on the curve, is not under the tolerance from the patch, and at a size of about 1e15 times the tolerance or more the rounding of the point alone exceeds that. An ellipse with radii 3e9 and 1e9 mm and a cylinder of radius 2e9 mm, at a tolerance of 1e-6 mm, give three of their four crossings, and radii ten times those give `Empty`; at a tenth of the size all four are found. The same ellipse as a spline can give three at the first size, by the way its points are rounded, but at ten times that it gives `BudgetExceeded`, because no parameter places a crossing to within the tolerance. The error `Geometry(Overflow)` comes only when a distance does not fit an `f64`.

**When it matters.** Only for a caller of `intersect` that passes sizes over the dynamic range, 1e11 times the tolerance (design.md); design.md has a boolean refuse such an operand.

**Options**
1. **Leave it to the caller's check of the extent.** Recommended: design.md puts the limit on the operands.
2. **Return an error** when the rounding of the distance at the curve's farthest point is over a fraction of the tolerance. This needs a new `IntersectError` variant, which `#[non_exhaustive]` allows, and a rule for lines, whose ends may be far away.

**Cost.** Option 2 is one check in `finish` in `crates/intersect/src/curve_surface.rs`, the variant, and tests just under and over the limit for each pair.

**Source.** P5-16 (PR #353, `crates/intersect/src/curve_surface.rs`).

## A touch that is off the patch is dropped with the crossings it stands for

**What.** A stretch of a curve that stays less than the tolerance from a plane or a cylinder gives one point, and the solvers choose it without looking at the patch. If that point is off the patch, `finish` drops it, and nothing is reported even if the curve crosses the patch elsewhere on the stretch. There are two ways to get there:

- **The point is past the edge of the patch.** A line that dips 5e-7 mm into a cylinder of radius 1 mm, at a tolerance of 1e-6 mm, crosses the wall 1e-3 mm to either side of its nearest approach. If the patch ends between the approach and one of the crossings, the result is `Empty` though that crossing is on the patch. It is the same for the middle one of three crossings on a stretch, and for a curve that starts on the stretch, before the approach.
- **The approach is within rounding of the tolerance.** The solvers measure the distance from the carrier in one way, and `finish` measures the evaluated point from the patch in another; the two differ by a few units in the last place. A dip that deep can be merged into one touch, which is then found to be a tolerance away and dropped. Of dips within 1e-15 mm of a tolerance of 1e-6 mm, on shapes of radius 0.5 to 20 mm turned at random and placed up to 35 mm from the origin, about one in ten to one in six gave `Empty` though the curve crosses the surface twice (100,000 for each pair of shapes). An ellipse with a flat peak at that distance from a cylinder can also give a touch between the two crossings, three points in all: from none to about a third of 50,000, depending on how the peak splits in two. A spline that comes that near to the tolerance can lose its touch in the same way.

An end of a curve does neither: it replaces the point of its stretch only if it is on the patch itself, and each point where a circle or an ellipse turns back is measured once, for the solver and for the ends.

**When it matters.** The first, when P5-22 cuts an edge that leaves a surface's domain while it grazes the surface: the two crossings of such a stretch are up to 0.09 mm apart for a radius of 100 mm at the default tolerance. The second, only when a curve peaks at the tolerance from a surface to about 1e-15 of its size, which input not built for it does not; design.md's guard band asks for 100 times the tolerance between features that are not coincident.

**Options**
1. **Let a touch stand for its crossings only if it is on the patch, as an end does.** Recommended: it is the same rule, and covers both. The solvers give each stretch's crossings along with its point, and `finish` falls back on them. It has to be settled first what contact a crossing has when the one it was merged with is off the patch.
2. **Leave it.**

**Cost.** Option 1 adds the crossings to `Root` in `crates/intersect/src/curve_surface.rs`, fills them in in `cylinder.rs` and `plane.rs`, and needs tests with the patch cut on each side of the approach for every pair.

**Source.** P5-16 (PR #322 for the rule for touches, PR #353 for the rounding; `crates/intersect/src/curve_surface.rs`).

## A crossing in the gap of an arc just short of a turn makes the seam a touch

**What.** An arc of a circle or an ellipse that falls short of a turn by less than the tolerance counts as closed, and its two ends are one point. If the curve would cross the plane or the cylinder in the missing piece, there is no root in the domain, so that point is `Tangent`, though the arc starts on one side and ends on the other. At a tolerance of 1e-6 mm, a circle of radius 1 mm that starts 3e-7 mm past a plane and ends 3e-7 mm before it gives one `Tangent` and, half a turn on, one `Transversal`. A whole turn from the same start gives two `Transversal` points.

**When it matters.** When a caller counts the crossings of a closed edge to tell inside from outside, and the edge's curve is not quite a whole turn, as in a file written with fewer digits.

**Options**
1. **Move a root in the missing piece to the nearer end.** Recommended: the ends are one point already, so the root is less than the tolerance from it.
2. **Leave it.** The contact follows the rule for ends, which says `Tangent` where there is no root in the domain.

**Cost.** Option 1 is a change to `placed` in `crates/intersect/src/curve_surface/cylinder.rs` and to the angles in `plane.rs`, and a test for each.

**Source.** P5-16 (PR #353, `crates/intersect/src/curve_surface.rs`).

## The search for faces that can meet sweeps along x only

**What.** `kernel`'s `faces_that_can_meet` sorts the face boxes by their low x and compares each with those that start before it ends. Bodies whose faces mostly overlap in x (a long plate along x, a stack along z) are compared nearly pair by pair.

**When it matters.** For operands with thousands of faces each. No timing has been taken.

**Options**
1. **Sweep along the axis on which the boxes are most spread out.** Recommended: a few lines, and the result is the same.
2. **A tree of boxes.** Better for large bodies in any arrangement, but much more code.
3. **Leave it.**

**Source.** PR #354 (task P5-21).

## A macOS-only fault shows first on the PR into `main`

**Limit.** The macOS jobs run only for changes going into `main`, so a PR into `gpullela/dev` is not tested on macOS.

**When it matters.** When a change breaks a test on macOS only. It is seen on the PR into `main`, where finding the dev PR that caused it takes longer and the fix holds up the release.

**Options**

1. **Leave it.** Recommended while such faults are rare: macOS runners are in short supply.
2. **Run the macOS jobs nightly** on `gpullela/dev`, which finds a fault within a day.
3. **Run them on dev's PRs again**, at the cost of the wait for runners.

**Cost.** Options 2 and 3 are workflow changes (`.github/workflows/`, protected), so they need the owner's OK.

**Source.** PR #367.

## Nothing checks the numbers and names in `docs/adr/`

**Limit.** Two decision files can share a number, because their names can differ, and a name that does not fit the pattern is not noticed.

**When it matters.** When two branches use the same number by mistake. A mention of `PR-<number>.md` then leads to two files.

**Options**

1. **A small test that reads the folder.** Recommended: it fails on a repeated number or a name that does not fit.
2. **Leave it.** The number is the pull request's own, so a clash needs a typing error.

**Source.** PR #372.

## A fitted edge whose error is near the tolerance touches a surface many times

**What.** `intersect_curve_surface` gives one point for each stretch of a curve that stays less than the tolerance from the surface. A spline fitted to a curve in the surface leaves the band and comes back wherever its error passes the tolerance, so one edge that was meant to lie in the surface gives many `Tangent` points and no `LiesIn`. An oblique ellipse in a cylinder of radius 10 mm, written as 50 cubics, is off the wall by up to 0.65 of the default tolerance and lies in it. If the cylinder is moved sideways by one tolerance, the same edge gives 20 `Tangent` points. With 64 cubics, off by up to 0.24, it gives 14.

**When it matters.** When a spline edge of an earlier boolean meets the face it was cut from and stores less than its error: P5-22 calls with the stored tolerance, and reads a `Tangent` as a contact to refuse.

**Options**
1. **P5-22 calls with the edge's stored tolerance**, which covers the error of the fit. Recommended: the edge says how far off it may be, and the result is then `LiesIn`.
2. **Merge touches with short gaps between them.** It needs a second threshold for the gaps.

**Cost.** Option 1 is nothing here. Option 2 changes the stretches in `crates/intersect/src/curve_surface/spline.rs`, `plane.rs` and `cylinder.rs`.

**Source.** PR #379 (P5-17, part 2), and PR #383, P5-17, part 3 (`crates/intersect/src/curve_surface/spline.rs`).

## A stretch of a spline in a plane or a cylinder is one point, without its length

**What.** A spline can lie in a plane or a cylinder for part of its length and then leave it. `intersect_curve_surface` gives one point for that part, as for any stretch in the band, and nothing says how long the part is. Which point of such a part is named is up to rounding, and so is which of two equally deep dips in one stretch.

**When it matters.** When P5-22, or the step that finds contacts, needs the piece of an edge that lies in a face: it gets one vertex where it needs two.

**Options**
1. **Add the stretch's two parameters to `CurveSurfacePoint`.** Recommended: the solver has them, and the type is `#[non_exhaustive]`, so no caller breaks.
2. **Leave it**, and let the step that needs the piece cut the edge at its knots first and ask about each piece. A part need not end at a knot.

**Cost.** Option 1 adds the ends of the stretch to `Root` in `crates/intersect/src/curve_surface.rs`, and bisection for where the curve enters and leaves the band.

**Source.** PR #379 (P5-17, part 2), and PR #383, P5-17, part 3 (`crates/intersect/src/curve_surface/spline.rs`).

## The contact of an end is judged without what is past it for a spline, and with it for a circle or an ellipse

**What.** An end less than the tolerance from the surface gets the contact of its stretch. For a circle or an ellipse the solver knows the rest of the curve past the end. A spline has none, so its end is `Transversal` if it is on the surface or past it and the curve is on its way through to the side on which it leaves, and `Tangent` if not: also where the curve is level at the end and would turn back there, or first runs level for the tolerance or more and then turns off. The two can differ where the curve turns back more than once in the band beside the end. Also, a spline that is nearest to the surface at an end of its domain gets no other point for that stretch: if the end is off the patch, a second, shallower dip of the same stretch that is on the patch is not reported, though it is for a circle or an ellipse.

**When it matters.** When a caller compares a circle's points with those of its spline, for a curve that hugs the surface.

**Options**
1. **Leave it.** Recommended: both answers follow the rule, and the difference needs two turns inside the band.
2. **Report the dip** when the end is off the patch: search the stretch again from the first place where the curve turns away.

**Cost.** Option 2 adds a second search to `touch` in `crates/intersect/src/curve_surface/spline.rs`.

**Source.** PR #379 (P5-17, part 2), and PR #383, P5-17, part 3 (`crates/intersect/src/curve_surface/spline.rs`).

## Rounding decides the contact of an end that is exactly on a surface, and a circle and its spline can differ there

**What.** Where a line or an arc crosses a plane or a cylinder exactly at its end, rounding puts the root in the domain or just past it, so `intersect_curve_surface` gives `Transversal` or `Tangent`. In random checks with a plane it was `Tangent` in about 35 to 50% of cases if the end was far from the origin of the model or of the plane, and for lines with a cylinder in up to about half. The same curve as a spline is steadily `Transversal`, because the solver for splines allows for rounding before it asks whether the end is on the surface and whether the curve is level there. The allowance is 16 steps of an `f64` at the curve's distance from the origin of the model. It has a cost where a curve ends very near a highest point but not at it. For an arc of radius 1 mm, 10 m from the origin:
- one that starts up to about 1e-5 mm after its highest point, on a plane through that point, is `Transversal`, though it starts just under the plane and moves away;
- one that starts up to about 5e-11 mm after its highest point, past the plane, is `Tangent`, though it only crosses it.

**When it matters.** When P5-22 reads the contact of an edge's end that lies on the other body's face: whether it is a crossing or a touch cannot be told from the edge alone. It takes an end that leaves the surface at a slope over 1/100 for a vertex either way; at a shallower one rounding still decides between a vertex and `TangentContact`.

**Options**
1. **Let P5-22 decide such a vertex from the faces around it**, and not from the contact of the end. Recommended: an edge that stops on a face neither crosses nor touches it by itself.
2. **Give lines, circles and ellipses the same allowance**, so that they are steadily `Transversal` too. It changes results that callers of P5-16 already see.

**Cost.** Option 2 changes `line` and `conic` in `crates/intersect/src/curve_surface/plane.rs`, and the same in `cylinder.rs`.

**Source.** PR #379 (P5-17, part 2) and PR #383, P5-17, part 3 (`crates/intersect/src/curve_surface/spline.rs`), and P5-16's solver (`plane.rs`, `cylinder.rs`).

## Rounding can make a crossing of a line or an arc that ends where it touches a cylinder

**What.** A line or an arc that touches a cylinder at its end should be `Tangent` there. Rounding can put the whole line a few units in the last place inside the cylinder, with a crossing on either side of the touch. The curve has one of the two, so `intersect_curve_surface` gives `Transversal`. Of 720 segments that start at their touch, turned by half a degree each, 2 to 138 came out so: 19 at a radius of 1000 mm about the origin, and 138 at a radius of 8 mm 13 m from it. For arcs it was up to 40, and none for arcs that touch a plane.

**When it matters.** When P5-22 reads the contact of an edge that ends where it touches the other body's face, as a fillet's edges do.

**Options**
1. **Take the rule of `intersect_curve_curve`**, where a curve crosses only if it gets a 1,024th of the tolerance or more past the other. Recommended, in a change of its own: it changes contacts that callers of P5-16 already see.
2. **Let P5-22 decide such a vertex from the faces around it**, as for an end that crosses a surface (above).

**Cost.** Option 1 changes `line` and `conic` in `crates/intersect/src/curve_surface/plane.rs` and `cylinder.rs`, with tests of touches in many places.

**Source.** PR #426, found in the review of P5-36, part 1; the code is P5-16's (`crates/intersect/src/curve_surface/cylinder.rs`).

## A spline that hardly moves on its first piece can get a touch at an end where it crosses

**What.** The end of a spline that is on a surface or past it is `Transversal` if the curve goes through there. To tell, the solver looks on the Bezier piece at the end for the first control point that moves by more than its rounding, and then on the next pieces. The rounding grows with the degree and with the distance from the surface's origin, and a short piece moves less. If no piece tells, the end is `Tangent`, and the crossing just after it is not reported.

- **A curve with a slope** is hit only near the edge of the dynamic range. The test case is a straight line that starts half a tolerance inside a cylinder of radius 10 mm, 1 km up its axis. In 200 equal pieces it gets `Tangent` if it goes out by up to about 2.3 tolerances at degree 5, 4.8 at degree 8 and 34 at degree 25. In one piece it is right at every degree, and so it is at degree 3 in 200 pieces.
- **A curve that is exactly level at its end**, and leaves it like `t^3`, is hit sooner. In cubics, 200 equal pieces get `Tangent` if the whole curve goes out by up to about 15 tolerances at 100 mm up the axis, and about 153 at 1 m. That is for a curve about 1 mm long. The limit grows with the furthest point of the curve: it is about 31 tolerances for one that runs from 100 to 200 mm up the axis.

**When it matters.** When an edge of many pieces stops just past a face of the other body, far from the origin or level with the face: P5-22 reads a `Tangent` as a contact to refuse.

**Options**
1. **Leave it.** Recommended: fitted edges are mostly cubics, and one of up to 200 pieces fails only if it is level at an end that is less than the tolerance from the surface.
2. **Bound the rounding of each control point as it is computed**, instead of by the degree and the size of the whole curve. The bound is then nearer to the real error, but `restrict` in `nurbs` has to return it.

**Cost.** Option 2 changes `restrict` in `crates/nurbs` and `rounding` and `heads_for` in `crates/intersect/src/curve_surface/spline.rs`.

**Source.** PR #383, P5-17, part 3 (`crates/intersect/src/curve_surface/spline.rs`).

## A spline that is level at its end can count as a crossing if a knot is very close to the end

**What.** An open spline that starts level on a plane and turns off like a parabola is `Tangent` there. If a knot is so close to the end that the curve moves by less than the allowance for rounding before it, `intersect_curve_surface` asks the next piece, extended back to the end. If the curvature changes at that knot, the extended piece has a slope at the end, and the end is `Transversal`. An example is the spline of degree 2 with knots 0, 0, 0, 1e-8, 1, 1, 1 and heights 0, 0, 2e-8, 1 over the plane. It rises by 2e-16 mm before the knot. With the knot at 1e-6 and the third height 2e-6 the answer is `Tangent`. It goes the other way too: a curve that slopes at its end only up to such a knot can be `Tangent`. In random splines cut at a level point, with a knot between 1e-6 and 1e-11 of the domain from the cut, a few percent of the ends were `Transversal`. Far from the origin of the model the allowance is larger, and a few were with a knot at 1e-4.

**When it matters.** When P5-22 reads the contact of an edge's end on the other body's face, and the edge was cut close to one of its knots.

**Options**
1. **Leave it.** Recommended: to within rounding the curve is the same as one that crosses at a shallow angle, and P5-22 can decide such a vertex from the faces around it, as for any end that is on a plane.
2. **Let the first piece decide, however short it is**, with no allowance for rounding. Rounding then decides whether an end is level, and an arc that starts level with the plane can come back as a crossing.

**Cost.** Option 2 changes `heads_for` in `crates/intersect/src/curve_surface/spline.rs`, and fails `an_arc_that_starts_or_ends_level_with_the_plane_touches_it_there_as_a_spline_too`.

**Source.** PR #379, P5-17, part 2 (`crates/intersect/src/curve_surface/spline.rs`).

## A closed spline whose ends are on either side of the tolerance can give a touch beside a crossing

**What.** A spline whose ends are less than the tolerance apart counts as closed, so one end can be less than the tolerance from a plane or a cylinder and the other not. The stretch then ends at the seam. A curve that comes down to 0.75 tolerances over the plane at its end, starts again at 1.25 tolerances and goes on through the plane gives a `Tangent` at the end and a `Transversal` just after the start, though it passes the plane once there. Ends whose heights differ by rounding only are taken for one point, so a circle or an ellipse written as a spline does not do this.

**When it matters.** When P5-22 cuts a closed edge whose curve closes only roughly, as in a file written with few digits, and its seam is about one tolerance from the plane. It reads a `Tangent` as a contact to refuse.

**Options**
1. **Leave it.** Recommended: both points are there, and design.md's guard band asks for 100 times the tolerance between features that are not coincident.
2. **Take the ends for one point however far apart they are.** An end that is past the tolerance is then not seen: a curve that is that far off the plane there could be said to lie in it, and two crossings to be a touch.

**Cost.** Option 2 drops the comparison with the rounding in `join_ends` in `crates/intersect/src/curve_surface/spline.rs`, and measures `LiesIn` before the ends are joined.

**Source.** PR #379 (P5-17, part 2), and PR #383, P5-17, part 3 (`crates/intersect/src/curve_surface/spline.rs`).

## A plane with a cylinder can report a point within the tolerance of an arc's end

**What.** Where a circle or an ellipse leaves a patch for less than the tolerance, the two parts on either side of the gap are reported apart. Two arcs can then end less than the tolerance from each other, and a part shorter than the tolerance is a point that close to the end of an arc. It happens too where a cylinder's turn is short of whole by less than the tolerance, say 1e-6 rad on a radius of 2 mm, and a patch cuts just past the gap: the result is an arc and an isolated point beside its end.

**When it matters.** It needs an edge of a patch within the tolerance of another cut or of the gap in the turn, which is rare, and nothing is lost. When P5-22 or a later task takes each point of a result for a contact of its own.

**Options**
1. **Leave it.** Recommended: whoever splits faces has to merge points within the tolerance of each other as it is.
2. **Join the parts in `surfaces`**, dropping a point that is within the tolerance of an arc's end and joining arcs across such a gap.

**Cost.** Option 2 is a pass over the ranges in `crates/intersect/src/surfaces/arcs.rs`, with tests at the threshold. A joined arc then leaves its patch over the gap.

**Source.** P5-13, part 2 (`crates/intersect/src/surfaces/arcs.rs`).

## A circle or an ellipse just past the edge of a plane's patch is not cut there

**What.** Where rounding is large, as for a plane almost along a cylinder's axis or for the circle that stands for a slightly tilted cut, `intersect_surfaces` does not cut a conic that goes past the edge of the plane's patch by no more than its allowance for rounding, which is at most half the tolerance. The arc and its p-curve on the plane then run past the edge. Its `error` is measured to the carriers, not to the patches, so it does not show how far. The P5-11 checker rejects such a result, with `PcurveOutsideDomain` and `ErrorUnderstated`.

**When it matters.** When a face operation expects the p-curve of an intersection curve to stay inside its face, or checks a result with the P5-11 checker.

**Options**
1. **Leave it.** Recommended: the curve is past the edge by no more than half the tolerance, and a line along an edge is treated the same way.
2. **Clamp the p-curve to the domain**, with the move added to `error`.
3. **Cut at the edge with no allowance.** Rounding then decides whether a grazing arc is cut, and on a long, flat ellipse that moves its ends a long way.

**Cost.** Option 2 builds a p-curve that is not the plain closed form, in `crates/intersect/src/surfaces.rs` and `pcurve.rs`. Option 3 changes `crates/intersect/src/surfaces/arcs.rs` and the tests of its thresholds.

**Source.** P5-13, part 2 (`crates/intersect/src/surfaces/arcs.rs`).

## A release is not checked for breaking changes

**Limit.** `release.yml` does not compare the public API with the last published version, so nothing stops a breaking change in a version whose number does not allow it.

**When it matters.** At the first patch release, such as `0.10.1`. Before 1.0 cargo reads a new minor version as breaking, so those may change anything.

**Options**
1. **A separate workflow that runs cargo-semver-checks before the tag.** Recommended. The owner reads its result before he approves.
2. **The same check as a job that the publish needs.** It then also stops a release when the tool itself fails.
3. **Leave it**, and compare by hand.

**Cost.** Options 1 and 2 add a workflow or a job under `.github/workflows/`, a protected folder, and a tool to install in CI.

**Source.** The `Release` workflow (`.github/workflows/release.yml`; [RELEASING.md](RELEASING.md)).

## The dry run of a release pins no dependency versions

**Limit.** `Cargo.lock` is not committed, so the dry run and the upload each pick dependency versions, and they can differ.

**When it matters.** When a dependency releases a broken version between the two. The packages hold the same code either way.

**Options**
1. **Leave `Cargo.lock` uncommitted.** Recommended: the upload does not build, and a project that uses the crates picks its own versions.
2. **Commit `Cargo.lock` and pass `--locked`.** Every pull request that changes a dependency then carries the lock file.

**Cost.** Option 2 changes `.gitignore` and the publish workflows, which are protected.

**Source.** The `First publish` and `Release` workflows ([RELEASING.md](RELEASING.md)).

## A new crate cannot be released together with a raised version

**Limit.** `Release` stops when crates.io does not have one of the crates, and `First publish` needs the new crate's own dependencies on crates.io at the same version. So a new crate that arrives with a raised version blocks both.

**When it matters.** At the next new crate that is to be published, such as `blend`.

**Options**
1. **Two steps:** release without the new crate, then publish it at the same version. Recommended while new crates are rare. [RELEASING.md](RELEASING.md) has the steps.
2. **Let `Release` publish the crates that come before the missing one and then stop.** After the first publish, a re-run does the rest. A release is then half out for a while on purpose.

**Cost.** Option 1 needs one more merge into `main` for each new crate. Option 2 changes `release.py` and its tests, in a protected folder.

**Source.** The `Release` workflow (`.github/workflows/release.yml`).

## The published packages are not yet what a reader of them expects

**Limit.** The tests of a published package do not all build from the package alone: some use `shape-checks` or `test-bodies`, which are never published, and some read files outside the crate's folder (`docs/usage.md`, the fixtures in `crates/topology/examples/data`). The examples in `README.md` and `docs/usage.md` write `geometry::` and the like where a project that depends on the packages writes `rcad_geometry::`. All nine packages carry the repository's one README.

**When it matters.** Once the packages are published: someone who runs a package's tests, or copies an example into their own project.

**Options**
1. **Make the examples use the `rcad_` names.** Recommended. They then need a place to run as doctests where the packages have no short names.
2. **Keep the tests out of the packages** with `exclude` in each manifest, which also makes the packages smaller.
3. **Leave it.** The libraries build and work as they are.

**Cost.** Option 1 changes where `README.md` and `docs/usage.md` run as doctests. Option 2 is a line per manifest.

**Source.** PR #477, the rename to `rcad-<crate>` (`docs/RELEASING.md`).
