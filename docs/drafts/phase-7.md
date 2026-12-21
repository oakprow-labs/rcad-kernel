# Draft: phase 7 (tessellation, STL and 3MF)

> **Draft, not approved.** Nothing here is in force until the owner approves
> its text. docs/design.md and docs/plan.md are protected, and this file
> changes neither.

Written on 2026-12-12 against the code of `main` at `86ab0bf`.

Labels are provisional and become plan numbers on approval:

- `P7-1` to `P7-12`, with `P7-9a`, are the **early stage**: planes and cylinders, and STL. It
  was accepted to run beside phase 4 (TR-7). Its tasks (section 5) are written
  to be copied into plan.md.
- `P7-13` to `P7-28` are phase 7 itself. `P7-L*` is later work.
- B\*, T\*, G\*, S\*, V\* and X\* are tasks in [tracks.md](tracks.md), P4-\* in
  [phase-4.md](phase-4.md), P5-\* in [phase-5.md](phase-5.md), P6-\* in
  [phase-6.md](phase-6.md), W-\* in [wgpu.md](wgpu.md).
  Plain numbers are plan.md's. P7-Q\* are this file's questions (section 10).

Contents: [1 Today](#1-what-exists-today), [2 Goal](#2-goal-and-non-goals),
[3 How the early stage works](#3-how-the-early-stage-works),
[4 Decisions](#4-decisions), [5 Early tasks](#5-tasks-early-stage),
[6 Phase 7 tasks](#6-tasks-phase-7), [7 Other kernels](#7-beside-other-kernels),
[8 Needs from other drafts](#8-needs-from-other-drafts), [9 Risks](#9-risks),
[10 Questions](#10-questions-for-the-owner),
[11 Contradictions](#11-contradictions-found),
[12 Proposed text](#12-proposed-text), [13 Sources](#13-sources).

---

## 1. What exists today

No tessellation code. These parts are used:

| Part | Where | What it gives |
|---|---|---|
| `Line`, `Circle`, `Plane`, `Cylinder`, `Line2`, `Circle2` | `geometry` | All the shapes a body can have today, apart from the NURBS curves |
| A p-curve has its edge's parameter | `Curve2` | One parameter gives the 3D point and its `(u, v)` on both faces |
| A seam is one edge used twice by one face | `Cylinder` | The two sides of a seam share points without special work |
| `orient2d`, exact for every finite input | `numeric` | Safe decisions inside a triangulator. There is no in-circle test |
| `StableId` on every entity; `Entities::id` | `topology` | What a triangle came from |
| `Face::same_sense` | `topology` | Which way is out |

Two gaps matter:

- `Body::validate` does not check that curves lie on their surfaces (S3 will),
  and skips the winding of loops that mix lines and arcs (S8a will not).
- Every halfedge has a face, so every body is closed. B1-B4 change that.

## 2. Goal and non-goals

**Goal.** Turn a body into triangles that are closed, no further from the body
than the caller asks, and labelled with the faces, edges and vertices they came
from. Write them as STL and 3MF.

**What `tessellate` promises**, for a body that it accepts:

1. **Closed.** Each side of each triangle is shared with exactly one other
   triangle, running the other way, by index and not by comparing coordinates.
2. **Near enough, both ways.** No point of the mesh is further from the body
   than the chord tolerance plus the body's linear tolerance, and the reverse.
3. **Facing out**, by the face's sense.
4. **Labelled** by stable ID.
5. **The same every time.** The order follows stable IDs, not storage.

Otherwise it returns a typed error. It never returns part of a mesh.

**What it does not promise.** That two *different* faces' triangles stay apart.
A tube whose wall is thinner than the chord tolerance can have its inner and
outer meshes cross. Where a plane face touches both, as a tube's end does,
P7-11 catches it. Elsewhere the caller must ask for a smaller tolerance
(P7-L4 would check it).

**Non-goals.**
- Reading meshes, repairing them, or modelling with them, as design.md says.
- Using a mesh to decide anything about a body. M1 already rejects it for volume.
- GPU buffers, drawing, `f32` display data: wgpu.md.
- Meshes for simulation, with quality guarantees or tetrahedra.

## 3. How the early stage works

```
edges ──> points, once per edge ──┬─> plane faces: exact 2D triangulation ──┐
                                  └─> cylinder faces: strips between rulings ┴─> Mesh ─> STL
```

**Edges first.** Each edge gets one list of points, and both its faces use that
list. So there is nothing to sew. A straight edge has its two ends. An end uses
the vertex's position, and points between come from the edge's 3D curve.

**How many steps.** An arc of radius `r` cut into steps of angle `s` is within
`r(1 − cos(s/2))` of its chords, which is never more than `r·s²/8`. The rule uses
`r/8·s·s <= d`, and `s <=` the angle limit. It needs no trigonometry, so
every platform gets the same counts, and it costs at most 3% more steps.

**Cylinders: every mesh point is on a ruling that the face shares.** Take the
angles of all the corners on a cylinder face, and divide each gap between them
evenly. Call these angles *columns*. Every arc on the face gets a point at every
column it crosses. Then no triangle needs to cross a column, so every triangle
has one side along a ruling.

That side is what makes this safe. Points on a cylinder and within any chosen
distance of it are **not** enough: the
[Schwarz lantern](https://en.wikipedia.org/wiki/Schwarz_lantern) has both, and
its facet normals and area are still wrong. With a side along a ruling, a facet's
normal is at most half a step from the surface's.

Between two columns the face is a stack of four-sided cells. Each is filled by
walking up its two sides in order of height. No predicate is involved.

**Columns spread.** Two faces on the same cylinder that share an arc must agree,
so they share one set of columns. Faces linked in this way form a *group*. The
plane on an arc's other side takes whatever points it gets.

**Planes.** The points in `(u, v)` form a polygon with holes. Arcs are now
chords, so loops that are apart can cross or change places. This is tested
exactly. If it happens, the arcs involved are divided further, for both their
faces, and the test is repeated (P7-11). Then the polygon is cut into triangles
by clipping ears, with `orient2d`.

**Two things it checks for itself,** so it needn't wait for S3 and S8:

- at every point used, the surface at the p-curve must be strictly within (`<`)
  the linear tolerance of the 3D point. Otherwise: `OffSurface`, naming the
  entity and the distance;
- each polygon's winding must agree with the face's sense. Otherwise:
  `WrongWinding`.

When S3 and S8a exist, these are a second line of defence, and stay.

## 4. Decisions

Each goes into decisions.md with its task.

| | Chosen | Rejected, and why |
|---|---|---|
| D1 | **Points on edges first**, shared by both faces | Meshing faces alone and then joining them: it compares positions, so it can leave gaps or join the wrong points |
| D2 | **Shared columns on cylinders** | Any triangulation in `(u, v)`, refined until its triangles are narrow: within tolerance, but facet normals can be far off |
| D3 | **Two levels of index.** One list of positions for the body. Each face has its own points (position index, normal, `(u, v)`), and triangles over those | One list of vertices with a normal: a rim needs two normals. Separate positions per face: closed only by comparing `f64`s |
| D4 | **Stable IDs in the mesh, no handles** | Handles: they go stale, and design.md keeps them internal |
| D5 | **Own type, `MeshTolerance`**: a chord distance and an angle | Reusing `Tolerance`: design.md forbids it. Distance relative to body size: the same face would change when another is added |
| D6 | **Ear clipping**, quadratic in a face's points | A sweep: faster, but much harder to get right with many collinear points, which is the usual case here. Delaunay: needs an in-circle test; comes in P7-15 |
| D7 | **`r·s²/8`** as the bound | The exact sagitta: needs `cos`, whose last bit differs by platform, so counts could too. Its inverse also loses digits for small `d/r` |
| D8 | **An unsupported shape is an error for the whole body** | Leaving the face out: the mesh would be open without a word |
| D9 | **Mesh files in their own crate**, `mesh-files`, over `tessellate` | Inside `tessellate`: design-changes.md 5.6 says why not. One crate per format: two very small crates |
| D10 | **Binary STL first** | Text STL: several times the size. Later (P7-L1), if someone needs its extra digits |
| D11 | **CPU only** | Compute shaders on patches (design.md's target): their output can't be written to a file without reading it back, and shared edges are hard. See P7-Q6 |

**The mesh type**, as a sketch:

```rust
pub struct Mesh {
    positions: Vec<Point3>,   // one per distinct point, in mm
    faces: Vec<FaceMesh>,     // in order of stable ID
    edges: Vec<EdgeMesh>,     // id, and position indices along the curve
    vertices: Vec<VertexMesh>,// id, and position index
    tolerance: MeshTolerance, // what was asked for
    revision: u64,            // the caller's own number, handed back
}
pub struct EdgeMesh {
    id: StableId,
    points: Vec<u32>,         // into `positions`
    same_face: bool,          // a seam: one face on both sides
    normal_angle: f64,        // the most its two sides' normals differ
}
pub struct FaceMesh {
    id: StableId,
    points: Vec<FacePoint>,   // position index, outward unit normal, (u, v)
    triangles: Vec<[u32; 3]>, // into `points`, anticlockwise from outside
}
```

- **Picking.** A triangle belongs to one `FaceMesh`, so its face is known. Edges
  and vertices are drawn and picked from their own lists.
- **Normals** are the surface's, reversed when `same_sense` is false. On a
  cylinder they are smooth across facets. On a rim each face has its own. They are
  always finite and unit length. At an apex or pole, where the surface has none,
  each triangle's corner has its own (P7-21).
- A seam's points appear twice in a face, with different `(u, v)` and the same
  position index.
- Coordinates are `f64`. A caller that needs `f32` converts, and chooses the
  origin.
- **Revision.** The caller passes a number and the mesh carries it. Rejected: a
  counter on `Body`, which every operator would have to advance; and one for the whole
  process, which is the global state that design.md rules out.

## 5. Tasks: early stage

It needs phases 1 and 2 (done), **23a** (shapes are recognised through
`records`) and **S2** (test bodies). It doesn't need B, T, S3 or S8.
**Before P7-7 merges, design.md must allow STL:** today it is a non-goal
(design-changes.md 5.1).

**Test support for all of these.** In the crate's `tests/`, sharing no code with
it, and using only the mesh's public lists:

- *closed:* a map of directed sides, by position index, each met once and its
  reverse once;
- *counts:* `V − E + F = 2 − 2g` for each connected part, with `g` known;
- *volume:* the sum of `a · (b × c) / 6`; in integers when coordinates are whole;
- *distance:* the shape's own equation, and brute force over all triangles.

Each is first shown to fail on a mesh spoiled by hand.

- [ ] **P7-1. The `tessellate` crate and its mesh type.** _Decisions (D3, D4)._
  - New crate over `numeric`, `geometry`, `records` and `topology`. `Mesh`,
    `FaceMesh`, `EdgeMesh` and `VertexMesh` as in section 4, with read access
    only. No tessellation yet.
  - A private builder that fails, with a typed error, unless: every index is in
    range; each side of each triangle is used exactly once and its reverse exactly
    once; and no triangle uses a position twice. `tessellate` will always go
    through it, so an open mesh can't be returned.
  - Counts are `u32`. A mesh that needs more is an error. So is one with more
    triangles than the caller's limit, checked before memory is reserved.
  - **Oracles:** a tetrahedron by hand passes. Then, one change at a time: a
    triangle removed, reversed, repeated; two tetrahedra sharing a side; an
    index one too large. Each gives its own error.
  - **Boundaries:** exactly the triangle limit passes (`<=`), one more fails.
  - The crate joins the workspace members; nothing protected in the root
    `Cargo.toml` changes.
  _Depends on: 23a (for `records`; nothing here uses it yet, so this can start
  without it if needed)._

- [ ] **P7-2. `MeshTolerance`, and steps on an arc.** _Decisions (D5, D7)._
  - A chord distance in mm, positive and finite; and an angle in radians, more
    than 0 and at most π/2 (`<=`). Nothing else can make one, and it has no
    conversion to or from `Tolerance`. No default (P7-Q2).
  - The step count for an arc of a given radius and angle: the smallest `n` with
    `r/8·s·s <= chord` and `s <= angle`, where `s` is the arc's angle divided by
    `n`. Found from a square root, then corrected by testing `n` and its
    neighbours with that same expression, so rounding in the root can't matter.
  - At least 2. One chord could coincide with a straight edge between the same
    two corners, or with another arc's.
  - A count over the triangle limit is an error, before any conversion to an
    integer can overflow.
  - **Oracle:** counts by linear search in the test, over a seeded set of radii
    from `1e-3` to `5e5` mm. The true sagitta, from `sin` in the test, is never
    over the chord distance beyond rounding.
  - **Boundaries** (full turn, all exact in `f64`): radius 8 and chord
    `(TAU/16)²` gives 16; the next `f64` down gives 17. A large chord with angle
    `π/8` gives 16; the next `f64` down gives 17. Angle `π/2` is accepted and the
    next `f64` up is not. Zero, negative, NaN and infinity are refused.
  _Depends on: P7-1._

- [ ] **P7-3. Is a polygon with holes sound?** _Pure 2D; private to the crate._
  - Input: an outer loop and any holes, as `(u, v)` points. Output: sound, or the
    first fault with the sides involved.
  - Sound means: at least three corners in each loop; no two sides meet except
    neighbours at their shared corner; the outer loop anticlockwise; holes
    clockwise, inside the outer loop and outside each other.
  - Every decision is an exact `orient2d` or a comparison of coordinates. A
    corner exactly on another side is a fault, as is a side that doubles back.
    A straight corner is not a fault: every rim on a cylinder has them.
  - Winding is taken at the corner with the lowest `v`, then the lowest `u`, as
    `validate()` does. Not shared with it: `topology` keeps that private, and
    two versions check each other.
  - Pairs of sides are found by sorting on `u`, so a sound polygon with many
    small sides doesn't compare every pair.
  - **Oracle:** whole-number polygons decided by brute force in `i128`.
  - **Boundaries:** a corner on a side, and one ulp either side of it; two loops
    sharing one corner; a hole equal to the outer loop; `-0.0` and `0.0`.
  _Depends on: P7-1._

- [ ] **P7-4. Triangles from a polygon without holes.** _Decision (D6)._
  - Clip ears. An ear turns strictly left (`orient2d`), and no other corner is
    inside it or on its boundary, apart from repeats of its own three corners,
    which P7-5 makes (document why those are safe). Among the ears, take the shortest new side, then the lowest
    index, so that the result is fixed.
  - Every corner is used, straight ones included. Leaving one out would open the
    mesh along that edge.
  - `n` corners give `n − 2` triangles, none of them flat. If no ear is left, that
    is an internal fault and a typed error, not a loop.
  - Quadratic in the corners of a face. State the time for 1000 and 10 000
    corners in decisions.md.
  - **Oracle:** whole-number polygons, with exact arithmetic in the test: every
    triangle has a positive doubled area, they add up to the polygon's, each side
    of the polygon is used once and each inner side once in each direction. The
    polygons are outlines of random groups of grid cells, which have many straight
    corners, and the same ones sheared by whole-number matrices.
  - **Boundaries:** a triangle; a triangle with straight corners on one, two and
    all three sides; a notch one ulp wide.
  _Depends on: P7-3._

- [ ] **P7-5. Holes.**
  - Join each hole to the rest by a pair of sides, then clip as before. Holes are
    taken from the one that reaches the highest `u`. It is joined from that corner
    to the nearest corner it can see, where nearest is by computed length and
    seeing is exact.
  - There is always one. At that corner the face fills the half-plane to the
    right, and no triangle has an angle of 180° or more. So in any triangulation a
    side leaves it to the right, and all holes further right are already joined.
    Put this argument in the code's documentation.
  - `n` corners and `h` holes give `n + 2h − 2` triangles.
  - **Oracle:** P7-4's, on groups of cells with holes; holes counted in the test by
    filling from outside.
  - **Boundaries:** two holes whose highest `u` is equal; a hole whose only visible
    corner is another hole's; a line of sight that passes exactly through a corner,
    which is blocked.
  _Depends on: P7-4._

- [ ] **P7-6. Bodies with flat faces: the first mesh.**
  - `tessellate(&Body, &MeshTolerance, &options) -> Result<Mesh, TessellateError>`.
    The options hold the body's `Tolerance` and the triangle limit.
  - It runs `validate()` first. It then places each vertex, fills in the edge and
    vertex lists, builds each face's polygon from its p-curves' ends, and checks
    and triangulates it. Polygons of faces with a false sense are reversed first.
  - The two checks of section 3, `OffSurface` and `WrongWinding`. Both the end of
    one p-curve and the start of the next are tested at a corner.
  - Refused by name: any shape but `Line` on `Plane` (P7-9 adds arcs); a face
    whose outer loop is a lone vertex. A lone-vertex *hole* is passed over: it
    removes nothing from the face, and its vertex has no point in the mesh.
  - The old two-sided sheets, such as the `square_sheet` example, lie on
    themselves. If both sides are cut along the same diagonal, P7-1's check fails. If
    not, the mesh is closed and has no volume. A test pins which, and P7-7 refuses to
    write it. P7-24 does sheets properly.
  - A body with no faces gives an empty mesh.
  - **Oracles:** a unit box has 8 points, 12 triangles and volume exactly 1. Boxes
    and L-shaped and U-shaped blocks with whole-number corners: exact volume from
    their unit cells. A box as a record with one face's sense false and its plane
    turned round gives the same triangles. Every stable ID of the body appears
    once. Saving and loading the body gives an equal mesh.
  - **Boundaries:** a p-curve shifted by exactly the linear tolerance (a power of
    two) is refused, the next `f64` below passes; chord tolerance equal to the
    linear tolerance passes, below it is an error, since the body itself isn't
    known that well.
  _Depends on: P7-2, P7-5, 23a, S2._

- [ ] **P7-7. Write STL.** _Decisions (D9, D10). New crate. Needs design.md 5.1._
  - New crate `mesh-files`, over `tessellate`. `write_stl(&Mesh, &options, impl
    Write)`, binary: 80 header bytes, a little-endian `u32` count, and 50 bytes a
    triangle. The header is fixed text that doesn't begin with `solid`, so no
    reader takes the file for a text one. Attribute bytes are 0.
  - STL has no units. We write millimetres, and the documentation says so.
  - **Rounding to `f32` is done once per position,** so triangles that met still
    meet. `-0.0` is written as `0.0`, since readers join points by comparing.
    - A triangle with two corners now equal is left out. This can't open the
      mesh: such a triangle's remaining two sides cancel each other.
    - A triangle with three different corners is always written, even if it is now
      flat. Leaving it out *would* open the mesh.
  - The normal comes from the rounded corners, in `f64`, so it agrees with their
    order; `0 0 0` for a flat triangle.
  - The caller may give an origin to subtract. The function returns how far a
    point moved at most, and how many triangles were left out. At 1 km an `f32`
    step is 0.06 mm. A coordinate too large for `f32` is an error, and so is a
    move over a limit the caller sets (P7-Q4).
  - Refused: a mesh whose signed volume isn't above zero, which is a body inside
    out. `validate()` doesn't find that today.
  - **Oracles:** the 684 bytes of a unit box, checked by hand against the layout and
    then kept as a golden file. A small reader in the test, written from the format
    description, gives the same volume, and closed by coordinates.
  - **Boundaries:** two positions that round to the same `f32`, and two that just
    don't; a move of exactly the limit (`<=` passes), and one `f64` over; the
    largest `f32`; a writer that fails half way returns its error.
  _Depends on: P7-6._

- [ ] **P7-8. Columns: where to cut each arc.** _Decision (D2). The hard one._
  - Group the cylinder faces that share an arc. Such faces have the same axis and
    radius. An arc with a plane on both sides is a group of its own.
  - For each group, in the frame of its lowest stable ID:
    - the angle of every corner on its faces, brought into one turn;
    - corners whose arc distance is strictly under the linear tolerance (`<`)
      share a column, measured from the column's first corner, going round,
      and across the place where the turn closes;
    - each gap between neighbours gets P7-2's count of even steps.
  - Each arc then has a point at every column strictly inside it. Its parameter
    comes from the inverse of its `Line2` p-curve, clamped to the domain. Its ends
    stay the model's vertices.
  - The result says, for each edge, its points in order and the *label* of each
    one's column. Faces compare labels, never angles.
  - A straight edge on a cylinder must have both ends on one column, else it isn't
    on the surface: `OffSurface`.
  - **Decision:** a group at a time. Rejected: each face passing its columns to its
    neighbours until nothing changes, where rounding can make a new column each
    time round.
  - **Oracle:** hand-written lists for a cylinder whose rims start at different
    angles; two half cylinders; a cylinder cut into three rings with seams at three
    angles. In every case, the points of two arcs on one face, between the same two
    columns, are equal in angle within `1e-14`, by the arcs' own equations.
  - **Boundaries:** corners exactly the tolerance apart along the arc (two columns)
    and one ulp closer (one); a corner one ulp before the seam; arcs running
    against `u`; a face that starts at a negative angle; a domain near
    `ParameterRange::MAX_ANGLE`.
  _Depends on: P7-2, P7-6._

- [ ] **P7-9. Cylinder faces, and arcs on planes.**
  - **Planes:** an arc adds its points to the polygon, at its `Circle2`'s `(u, v)`.
  - **Cylinders:** between two neighbouring columns, take the pieces of arc that
    cross, sort them by `v`, and pair them: the face is between the first and second,
    the third and fourth, and so on. Their directions must alternate as the face's
    sense says, else `WrongWinding`. Two that touch or change order are
    `LoopsTouch`.
  - Each pair bounds a cell. Its two sides hold every point of the face on those
    columns between the pair, in order of `v`. Walk up both, each time advancing the
    side whose next point is lower, the left one if equal. Each step is a triangle
    with one side on a ruling.
  - Interior points: none are needed. Normals point away from the axis, or towards
    it when the sense is false.
  - **Oracles:** a cylinder with `n` steps has `2n` points, `4n − 4` triangles and
    volume `n/2·r²·sin(2π/n)·h`, to rounding. Every point of every facet, sampled, is
    between `r·cos(s/2)` and `r` from the axis. Every facet's normal is
    perpendicular to the axis, and within `s/2` of the surface's normal at its
    corners: this is the lantern test. A ring of 1000 random rectangular holes cut
    in a cylinder face: the triangles' area in `(u, v)` is the polygon's.
  - **Boundaries:** a quarter-turn angle limit, so `n = 4`; a hole with a corner on
    a ruling that another hole's side lies on; a hole touching a rim is an error.
  _Depends on: P7-8. If large, planes first._

- [ ] **P7-9a. What a viewer needs to know.** _Decision._
  - `EdgeMesh::same_face`, from the topology; and `normal_angle`, the largest angle
    between the outward normals of the edge's two sides, over its points. On planes and
    cylinders it is the same all along an edge. On other surfaces it is the largest at
    the points, not a bound, and the documentation says so.
  - `EdgeMesh::is_smooth(limit)`: `normal_angle <= limit`.
  - The mesh's bounding box, from its positions, and none for an empty mesh. The
    tolerance asked for, and the caller's revision.
  - **Decision:** the angle. Rejected: a fixed "smooth" or "sharp" flag, whose limit
    depends on the use; the kernel's `1e-11` rad would call an imported tangent edge
    sharp. Also rejected: "seam" as a third kind beside them, since a seam can be sharp.
  - **Oracles:** every edge of a box gives π/2, within `1e-15`; a rim gives π/2; a
    cylinder's seam is `same_face` and 0; two half cylinders meet at 0 without being a
    seam; a slot's straight side meets its round end at 0 (each 0 within `1e-14`). The box equals the smallest
    and largest coordinates found in the test.
  - **Boundaries:** a limit equal to the angle, and one `f64` under it.
  _Depends on: P7-9._

- [ ] **P7-10. Curved bodies, end to end.**
  - No new method: the bodies, the promises of section 2, and what they turn up.
  - A cylinder of each size from `1e-3` to `5e5` mm; a plate with a round hole, from
    a hand-written record (P4-20's operator isn't needed); a half cylinder; a slot
    with round ends; a pipe; a stack of three rings sharing arcs; each of them
    turned and moved.
  - **Oracles:** closed form. A plate `a × b × c` with a hole of `n` steps has
    `8 + 2n` points, `16 + 4n` triangles, genus 1 and volume
    `c·(ab − n/2·r²·sin(2π/n))`. Distance in both directions: points of the body from
    its own equations, against the nearest triangle by brute force. Halving the chord
    tolerance never gives fewer triangles, and the volume error falls about as the
    tolerance does.
  - **Boundaries:** at 1 km from the origin.
  _Depends on: P7-9, P7-7 (its files are read back too)._

- [ ] **P7-11. Loops that cross once arcs are chords.** _Decision._
  - P7-3 reports a fault that real arcs don't have: a hole close to a rim, an arc
    close to a straight side, or a hole in the sliver between an arc and its chord.
    Double the step count of the gaps the two loops' arcs lie in, for the whole group,
    and check again every plane face of that group.
  - It stops when the arcs involved are strictly within (`<`) the linear tolerance of
    their chords and still meet. Then the loops themselves are closer than the
    tolerance: `LoopsTouch`, naming both.
  - No face is triangulated until every face is sound, since an edge may change.
  - **Decision:** stop at the tolerance. Rejected: a fixed number of tries. OpenCascade
    documents five; it needs no tolerance, but whether a body succeeds then depends
    on the first count.
  - **Oracle:** a hole of radius 1 beside a rim of radius 10, with gaps from `1` down to
    `1e-4` mm: closed, genus 1, and the hole still a hole, by point-in-polygon in the
    test. A thin tube with a chord tolerance ten times its wall.
  - **Boundaries:** a gap just over, exactly at and just under the linear tolerance,
    with the result stated for each. A hole that fits wholly in the sliver, so that
    no sides cross.
  _Depends on: P7-9. Until it lands, such a body is an error._

- [ ] **P7-12. Close the early stage.**
  - An example that writes a `.stl` for each example body; a section in
    docs/usage.md, tested as the rest is; what is left out, in docs/enhancements.md.
  - A seeded stress run over every body the tests can build, at random tolerances
    and placements, with every promise of section 2 checked.
  - The files opened in two slicers or viewers by hand, with their versions recorded.
    They are tools we run, never dependencies.
  _Depends on: P7-10, P7-11._

**Order.** P7-1 to P7-5 and P7-7 are in new crates and conflict with nothing.

| Wave | Tasks | What can be seen |
|---|---|---|
| 1 | P7-1, then P7-2 and P7-3 | |
| 2 | P7-4, P7-5 | |
| 3 | P7-6, P7-7 | A box, in a file |
| 4 | P7-8, P7-9, then P7-9a | A cylinder. W-2 can start |
| 5 | P7-10 and P7-11, then P7-12 | Any body with planes and cylinders |

**What phase 4 changes under it.**
- **B1** makes `parent_loop()` and `pcurve()` optional. Whichever lands second makes
  the small change. A body with free edges is refused by name until P7-24.
- **T1** gives edges their own tolerance. Until P7-25, a loose edge may be refused as
  `OffSurface`.
- **Extruded and revolved bodies** (P4-22 to P4-25) with straight and round profiles
  are covered at once. The rest are refused by name.

## 6. Tasks: phase 7

Shorter, since the code under them doesn't exist. Each still needs its tests and
boundaries written out before it is approved. "First version" is P7-13 to P7-28.

### Files

- [ ] **P7-13. A ZIP file with stored parts.** _Decision._ In `mesh-files`: local
  headers, CRC-32, central directory, no compression. Our own code. Rejected: a ZIP crate. A fixed date, so equal input
  gives equal bytes. 4 GiB and 65 535 parts are errors: no ZIP64.
  **Oracle:** published CRC-32 check values; an archive by hand; unpacked by
  a standard tool, by hand.
  **Boundary:** the size limits, at and over, with a fake writer.
  _Depends on: P7-7. The format description needs its terms checked (P7-Q5)._
- [ ] **P7-14. Write 3MF.** One object, in millimetres, positions in `f64` digits that
  read back exactly. The [core
  specification](https://github.com/3MFConsortium/spec_core/blob/master/3MF%20Core%20Specification.md)
  asks for what we promise: every edge shared by exactly two triangles, in opposite
  directions, facing out, and at least four triangles. It prefers coordinates in the
  positive octant: an option places them there.
  **Oracle:** a small reader in the test; a golden file by hand.
  **Boundary:** indices at and over the specification's limit of `2^31`.
  _Depends on: P7-13. Package details and terms: P7-Q5._

### Triangles on surfaces that curve both ways

- [ ] **P7-15. Exact in-circle test.** In `numeric`, in three stages as `orient2d` is
  (Shewchuk's paper, in design.md). **Oracle:** exact integers; whole-number points on
  one circle give zero. **Boundary:** one ulp in and out. _Depends on: nothing._
- [ ] **P7-16. Delaunay triangles in a polygon.** Flip P7-5's inner sides until none
  fails the in-circle test; boundary sides stay. Points on one circle: no flip, so it
  ends. **Oracle:** brute force over all corners. _Depends on: P7-5, P7-15._
- [ ] **P7-17. How far can a triangle be from its surface?** _Decision._
  - For a triangle with extents `Δu`, `Δv`, in which the second derivatives are at
    most `M_uu`, `M_uv`, `M_vv`, every point is within
    `(M_uu·Δu² + 2·M_uv·Δu·Δv + M_vv·Δv²)/8` of the surface at the same `(u, v)`.
    Derived here from Taylor's theorem; Filip, Magedson and Markot (1986) is the known
    source for bounds of this kind (its text is still to be read).
  - Closed form for each analytic surface. For NURBS, from control points on each
    piece. Also a bound on how far the normal turns.
  - Decision: proven bounds. Rejected: sampling, which can miss a bump.
  - **Oracle:** dense samples never beat the bound, and come within a stated factor.
  _Depends on: 28, G5-G7. Analytic first, NURBS second; shares P5-61's work._
- [ ] **P7-18. Points on any edge.** Ellipses and splines, cut where the curve's
  second derivative and *both* faces' bounds ask for it, and always at breaks.
  **Oracle:** an ellipse's own equation. _Depends on: P7-9, G3, 28._
- [ ] **P7-19. Refine a face.** _Decision._ Insert points until every triangle meets
  the distance and the normal limit. Work in `(u, v)` scaled by the surface's lengths, so
  that triangles are well shaped in space. Boundary sides are never cut here: if one must
  be, the edge is refined and both faces start again. Decision: Delaunay refinement
  (Ruppert; Chew for curved surfaces; sources to confirm). Rejected: a regular grid,
  trimmed, whose triangles at the trim are poor. A limit on triangles always ends it.
  **Oracle:** P7-17's samples; normals and area, as in the lantern test.
  _Depends on: P7-16, P7-17, P7-18._

### Each surface

- [ ] **P7-20. Cylinders cut at an angle.** The columns stay. An oblique edge gets a
  point where it crosses each column: in closed form for an ellipse, by root finding on a
  fitted p-curve. Cells become trapezoids. Groups no longer have to share
  a radius: two crossing cylinders share an edge, and each adds points to the other.
  Show that this ends. **Oracle:** P5's volumes. _Depends on: P7-9, G3, S7._
- [ ] **P7-21. Cones.** Rulings again, so columns work, with the larger radius setting
  the steps. The collapsed side is P4-18's marker. The apex is one position, and one
  `FacePoint` for each triangle that ends there, with the cone's normal at the middle of
  that triangle's angle. A sphere's pole gets its limit (P7-22). A spline's collapsed side
  gets the limit along its own `u`, or the triangle's normal if there is none (P7-23). **Oracle:** frustum and cone volumes with
  `n` sides. _Depends on: P7-9, G5; P4-19 for the apex._
- [ ] **P7-22. Spheres and tori.** Through P7-19, with poles as above. **Oracle:**
  distance from the centre, or from the ring; `V − E + F`. _Depends on: P7-19, G6, G7,
  P4-19._
- [ ] **P7-23. NURBS faces.** Split at breaks; trimmed by any loop; collapsed sides.
  The lofted validation case of design.md. **Oracle:** a cylinder and a sphere patch
  as exact NURBS, against their own equations. _Depends on: P7-19, 28, P4-19._

### Bodies, updates and closing

- [ ] **P7-24. Sheets.** A free edge's points are used once. The mesh says which of its
  sides are free, and P7-1's check accepts exactly those. STL writes a sheet; 3MF
  refuses it, since its mesh must be closed. **Oracle:** B2's square, annulus and tube.
  _Depends on: P7-9, B4._
- [ ] **P7-25. Loose edges and vertices.** Each entity's own tolerance in `OffSurface`
  and in the promise. The mesh reports the largest distance it found. _Depends on: T2._
- [ ] **P7-26. Re-tessellate only what changed.** _Decision._
  - `retessellate(&Body, &Mesh)`: a face is reused if its shape, sense, loops and edge
    points are the same as last time. Others are rebuilt. The result equals a full run,
    which is also the oracle.
  - The mesh keeps what it was made from, as records. **Decision:** compare those.
    Rejected: trusting that the same stable ID means the same shape. It doesn't: an
    offset or drafted face keeps its ID and moves (phase-features.md, section 6).
  - P6-15's change report can skip comparing shapes. It is never needed for correctness,
    and is **not enough** alone: see section 11, item 8.
  - A changed corner on one cylinder can change its whole group. The result lists the
    faces, edges and vertices that are unchanged since the old mesh's revision, which it
    names, so that W-10 uploads the rest. The new revision must differ from the old.
  - Position indices of reused faces may change. Say which data stays the same.
  _Depends on: P7-9. Works better with P7-19._
- [ ] **P7-27. Several pieces and voids.** A part per shell; a void's triangles face into
  the cavity. Most of it works already: this is the tests, and one 3MF object per piece.
  _Depends on: V1, P7-14._
- [ ] **P7-28. Close.** Real files at three tolerances, all promises checked;
  timings recorded; usage guide. _Depends on: the rest._

### Later

| | What |
|---|---|
| P7-L1 | Text STL, with all digits |
| P7-L2 | A chord tolerance set for single faces |
| P7-L3 | Faces in parallel. They are independent once edges are done. No new dependency |
| P7-L4 | Check that the mesh doesn't cross itself, and refine where it does |
| P7-L5 | 3MF: compression, colours by face |
| P7-L6 | A faster triangulator, if P7-4's timing matters |
| P7-L7 | Coarser versions of a mesh for distant views, if W-\* asks |

## 7. Beside other kernels

From documentation only, read on 2026-12-12: OpenCascade's
[mesh guide](https://occt3d.com/dev/doc/overview/html/occt_user_guides__mesh.html)
and truck's
[tessellation module](https://docs.rs/truck-meshalgo/latest/truck_meshalgo/tessellation/index.html).

| Capability | Open kernels | Early stage | Target | Closed by |
|---|---|---|---|---|
| Distance and angle limits | OCCT: both; also a relative distance. truck: a tolerance | Both | Both, also by face | P7-L2 |
| Shared points on edges | OCCT: edges first, reused by both faces | **Yes** | Yes | P7-6 |
| A tolerance under the body's own | OCCT: raised to the shape's | An error | Same | P7-6 |
| A face that fails | OCCT: left out, with a status | **An error. Never a mesh with a gap** | Same | P7-1 |
| Loops that cross | OCCT: up to five tries, then left out | Until the body's tolerance | Same | P7-11 |
| Proven distance | OCCT: not documented | **Yes** | Yes | P7-17 |
| Bound on normals | OCCT: angle inside B-spline faces only | **Yes** | Yes | P7-19 |
| Cone, sphere, torus, NURBS | OCCT: yes. truck: shapes with its traits | No | Yes | P7-21 to 23 |
| What a triangle came from | OCCT: a mesh per face (source to confirm) | **Stable IDs** | Same | P7-1 |
| STL | OCCT: yes (source to confirm) | Write, binary | Same; reading is a non-goal | P7-7 |
| 3MF | (source to confirm) | No | Write | P7-14 |

## 8. Needs from other drafts

**What wgpu.md asks for** (its section 8), item by item:

| | Need | Answer |
|---|---|---|
| 1 | `f64` positions; outward unit normals, finite at poles | Met: P7-6, P7-9; poles in P7-21 to 23 |
| 2 | Anticlockwise from outside | Met: P7-6 |
| 3 | Each face's triangle and vertex range, with its ID | Met in another form: each `FaceMesh` holds its own points and triangles. Packed one after another, they are the ranges |
| 4 | Edge lines with both faces' exact points | Met: both are indices into one list, so the `f64`s are the same ones |
| 5 | Seam, smooth or sharp | Met as `same_face` and an angle, with `is_smooth(limit)`: P7-9a. The limit is the viewer's choice |
| 6 | Vertex points with IDs | Met: P7-6. A vertex alone in a face has none |
| 7 | A revision, and unchanged faces since one | The caller's number, carried: P7-9a. Unchanged faces: P7-26 |
| 8 | Bounding box | Met: P7-9a |
| 9 | The chord tolerance used | Met: P7-9a, with the angle |
| 10 | No wgpu types, `f32` or GPU layout | Met. `mesh-files` makes its own `f32`s |

Because the revision is the caller's, two meshes made with the same number look alike.
`render` should count its own uploads if it can't trust the host to do so.

**What phase-6.md asks for:** a mesh per face and points per edge, kept by stable ID: met.
An equal ID is never taken to mean unchanged: P7-26's decision.

**What this file needs:**
- **phase-6.md:** P6-15's "same", as it is worded. Its claim about old meshes is
  corrected (section 11, item 8).
- **wgpu.md:** it doesn't use `(u, v)`. If nothing else does by P7-26, the field can go.
- **tracks.md:** S2 now includes a block with a hole and half a cylinder, and section 6
  names P7-Q3. S0 (the `kernel` crate) isn't needed.
- **phase-4.md:** P4-18's marker now says which `(u, v)` path to use at a pole.

## 9. Risks

- **P7-8 is the one to get wrong.** Angles that should be equal differ by rounding, on
  arcs with different frames. Labels are the answer, and the merge rule is where bugs
  will be. It is a separate task for that reason.
- **Time on large faces.** A 1 km cylinder at `0.001` mm has about 50 000 steps. Its side
  is fast, but its caps are ears on 50 000 corners. The limit on triangles doesn't catch
  this. P7-4 records the timing; P7-L6 is the way out.
- **Thin walls** (section 2). Printing is where this shows. Documented on the function.
- **Review time.** Thirteen tasks compete with phase 4 for three PRs at a time (P7-Q1).
- **3MF's sources.** The package layer rests on other specifications whose terms nobody
  has read yet.

## 10. Questions for the owner

- **P7-Q1. When does the early stage start?** **Recommended:** after 23a and S2, with at
  most one of the three open PRs at a time, so phase 4's prerequisites keep the other two.
  P7-1 to P7-7 give a box in a file in seven PRs.
- **P7-Q2. Default tolerances?** **Recommended: none yet.** The caller gives both, and the
  guide suggests `0.01` mm and 15°. A default is easy to add and hard to change.
- **P7-Q3. May it run without S3 and S8a?** tracks.md said it needs both.
  **Recommended: yes,** with the checks in section 3. Otherwise it waits for B1-B4, T1
  and T2 as well.
- **P7-Q4. STL far from the origin.** `f32` moves points by up to 0.03 mm at 1 km.
  **Recommended:** an error when a point moves more than the limit, which is the chord
  tolerance unless the caller says otherwise; and the option to subtract an origin.
  Alternative: only report it, which nobody will read.
- **P7-Q5. 3MF's terms.** The specification's repository is labelled BSD-2-Clause; the
  licence text itself, and the terms of the ZIP and package specifications it builds on,
  have not been read. **Recommended:** read and record them as P7-13's first step, and
  stop and ask if any is unclear. No schema text is copied in any case.
- **P7-Q6. Compute shaders in design.md.** It names GPU patch evaluation as the target, and
  a CPU method as a stand-in. Files need closed `f64` meshes, which the CPU gives.
  **Recommended:** the CPU method is the kernel's. This is W-Q4, asked there too with the
  same recommendation; one answer serves both.
- **P7-Q7. The names** `tessellate` and `mesh-files`. The first is design.md's.
  **Recommended:** both as they are.

## 11. Contradictions found

1. **design.md forbids STL today** ("File formats other than the debug
   JSON"). The owner has agreed to STL and 3MF, but the text isn't changed yet. P7-7 must
   wait for design-changes.md 5.1.
2. **plan.md's phase 7 says "then rendering"; design.md's non-goals exclude rendering.**
   Section 12 takes it out of phase 7. The rest is wgpu.md's first question.
3. **design.md puts tessellation at "phase 3+", plan.md in phase 7.** design-changes.md
   1.11 and 5.6 already fix this, but both say phase 7 only. They need the early stage.
4. **tracks.md section 6 says planes and cylinders need S3 and S8a.** S3 waits for T2,
   T1 and B4, so "beside phase 4" would mean after most of its prerequisites. P7-Q3.
5. **tracks.md section 6 asks for a bound "from second derivatives".** On its own that
   bounds distance, not normals (section 3). D2 and P7-19 add the rest.
6. **plan.md says to decompose a phase only once the one before is done.** The early stage
   rests on finished code. Section 6 doesn't, and shouldn't go into plan.md yet.
7. **phase-features.md notes that its results need cones, spheres and tori.** The early
   stage can't show a fillet's corner. P7-19, 21 and 22 would have to move before that
   phase if its results are to be looked at.
8. **Corrected there. phase-6.md said that if a face is "same", "its old mesh still fits its neighbours".**
   Not always. Two faces on one cylinder that share an arc also share columns. A new corner
   on one of them, away from the arc, adds a column, so the arc gets a point and the other
   face must be meshed again. P7-11 can do the same to faces whose arcs it divides further.
   The rule must be: same, **and** its edges' points are the same. P7-26 checks both.

## 12. Proposed text

### design.md, Phasing

Replaces the phase 7 bullet of design-changes.md 2.1 and 5.3:

```markdown
- **Phase 7 — tessellation**, with STL and 3MF export. Its first stage, planes
  and cylinders with STL, runs beside phase 4.
```

### design.md, Tolerance model, Tier 3

Add after the paragraph:

```markdown
It is two values, a distance and an angle. The distance holds both ways: no point
of the mesh is further from the body, nor of the body from the mesh, than it plus
the body's own tolerance. The angle bounds how far the surface turns across one
step, because a small distance alone says nothing about a facet's direction.
```

### design.md, Rendering boundary

design-changes.md 5.6 holds the merged text of the whole section. This file's part is:

```markdown
**Meshes.** Each edge is divided once and both its faces use those points, so a
mesh is closed by construction. A mesh that isn't closed is never returned: a face
that can't be meshed is an error for the body. Each triangle, edge line and point
carries the stable ID of what it came from. Positions are `f64`.
```

### design.md, Crate layout

```text
- (later) `tessellate` — B-rep → triangle mesh
```

```markdown
- `tessellate` — B-rep → triangle mesh, with stable IDs; over `numeric`,
  `geometry`, `records` and `topology`. It doesn't need `kernel`
- `mesh-files` — STL and 3MF, written only; over `tessellate`
```

### design.md, Testing strategy

```markdown
- **Meshes.** Every mesh in a test is checked for closedness, Euler
  characteristic, distance to the shapes' own equations and, where there is one, a
  closed-form volume for its number of sides.
```

### plan.md

1. A section **"Early tessellation, beside phase 4"** with P7-1 to P7-12 (and P7-9a) as in section 5,
   numbered by the owner.
2. The phase 7 line. It replaces the one in tracks.md section 6; wgpu.md's entry for the
   render layer follows it:

```markdown
- **Phase 7 — tessellation.** The remaining surfaces, sheets, updates by face, and
  3MF. Planes, cylinders and STL come earlier, beside phase 4.
```

## 13. Sources

Read on 2026-12-12. Formulas without a source were derived here. The counts and
Euler characteristics in P7-2, P7-9 and P7-10 were checked by a small script.

| Source | Used for |
|---|---|
| [Library of Congress, STL binary](https://www.loc.gov/preservation/digital/formats/fdd/fdd000505.shtml) | Byte layout. It reports no patent or licence concerns |
| [Wikipedia, STL](https://en.wikipedia.org/wiki/STL_(file_format)) | The `solid` header rule, no units, negative coordinates in practice, zero normals. Facts only; text is CC BY-SA |
| [3MF core specification 1.4.0](https://github.com/3MFConsortium/spec_core/blob/master/3MF%20Core%20Specification.md) | Mesh rules, units, stored parts. Terms: P7-Q5 |
| [OpenCascade mesh guide](https://occt3d.com/dev/doc/overview/html/occt_user_guides__mesh.html) | Section 7, P7-11. Documentation only |
| [truck tessellation](https://docs.rs/truck-meshalgo/latest/truck_meshalgo/tessellation/index.html) | Section 7 |
| [Wikipedia, Schwarz lantern](https://en.wikipedia.org/wiki/Schwarz_lantern) | Why distance isn't enough |
| Shewchuk, in design.md's references | Exact in-circle test. [His page](https://www.cs.cmu.edu/~quake/robust.html) confirms that the method covers it |
| Filip, Magedson, Markot, *Surface algorithms using bounds on derivatives*, CAGD 3(4), 1986 | P7-17. Record found ([index](https://scilit.com/publications/531c2c9c40328e7032ecdf5149a04637)); text not read |
| Ruppert; Chew, on Delaunay refinement | P7-19 (source to confirm) |
