<div align="center">

# rcad

**An exact B-rep CAD kernel for agent-driven modeling, written from scratch in Rust.**

[![CI](https://github.com/oakprow-labs/rcad-kernel/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/oakprow-labs/rcad-kernel/actions/workflows/ci.yml)
[![Licence: AGPL-3.0-only](https://img.shields.io/badge/licence-AGPL--3.0--only-blue.svg)](https://github.com/oakprow-labs/rcad-kernel/blob/main/LICENSE)
![Rust 2024](https://img.shields.io/badge/rust-2024_edition-orange.svg)
![Status: experimental](https://img.shields.io/badge/status-experimental-red.svg)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/18856/badge)](https://www.bestpractices.dev/projects/18856)

[Usage guide](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/usage.md) · [Status](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/STATUS.md) · [Progress](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/PROGRESS.md) · [Live progress](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/STATUS.md#progress) · [Plan](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/plan.md) · [Design](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/design.md) · [Decisions](https://github.com/oakprow-labs/rcad-kernel/tree/main/docs/adr/)

</div>

> [!WARNING]
> rcad is an experimental research project and a work in progress. Its API
> changes without notice, and it is not ready for production use.

rcad models solids as a boundary representation (B-rep): faces bounded by
edges and vertices, each attached to exact geometry such as a plane or a
cylinder. Its priorities, in order, are correctness, room to grow toward a
parametric feature history, then speed.

- **Correct by construction.** Topology changes only through Euler
  operators. Each one checks its input, and either succeeds or leaves the
  body as it was.
- **Checked.** `validate()` checks the links, the Euler-Poincaré formula,
  connectivity, that vertex coincidence is transitive, and loop winding, which
  it decides exactly. `validate_structure()` does the same without the winding,
  for a body that is part-built.
- **Tolerances are explicit.** Every tolerant comparison takes a `Tolerance`,
  in millimetres and radians. The orientation and coincidence predicates are
  exact for the coordinates they are given. Defaults follow Parasolid's
  published precision.
- **No panics on bad input.** APIs return `Result`, so the kernel is safe to
  call over FFI.
- **Few dependencies.** The core crates depend on nothing outside the
  workspace, except optional `serde`.

## At a glance

| | Feature | Where |
|:-:|---|---|
| ✅ | Lines, circles, ellipses, planes and cylinders, with p-curves | Phase 1 |
| ✅ | Halfedge B-rep, changed only through Euler operators | Phase 1 |
| ✅ | `validate()`, saving and loading records, JSON | Phase 1 |
| ✅ | Exact orientation, vertex coincidence and loop winding | Phase 2 |
| ✅ | NURBS curves and surfaces with knot insertion, splitting of curves, and curves fitted through or near points. Splines of all three kinds are saved and loaded. Curves are fitted to a tolerance, alone or on shared knots, with a bound between the points. Surfaces are fitted to a grid of points, on given knots or to a tolerance | Phase 3 |
| ✅ | Open surfaces, a tolerance per entity, spheres and tori, area and volume: free halfedges in the types, records and structure check, a tolerance on vertices and edges, the change report in the `kernel` crate with a join of two steps, test bodies, the cone, the sphere, the torus, operators that remove faces and cap a boundary, turning a body inside out, one seam rule for every periodic surface, a check that a solid faces outward, p-curves fitted at their edge's parameter, the winding of every loop, one-sided sheet fixtures, and area and volume of faces, shells and bodies | Shared tracks |
| ✅ | Extruded, revolved, lofted and swept bodies: surfaces from curves (extruded, revolved, lofted, swept to a tolerance), planar profiles, frames along a path, the operator that makes a hole through a solid, a builder for layered solids and sheets from given geometry, extruded solids and sheets from a profile with any holes, revolved solids from a profile without holes, by a part turn or a full one, with plane, cylinder, cone, sphere, torus and spline sides, rings included, lofted and ruled bodies, with sharp sections and point ends, and swept bodies, with a test that saves and loads a body from every operation | Phase 4 |
| 🚧 | Booleans: `rcad_kernel::boolean` unites, intersects and subtracts solids of planes and cylinders that cross cleanly, and refuses the rest with a typed error. Touching shapes and shared faces come later | Phase 5 |
| 💤 | A feature tree, tessellation | Phases 6–7 |

[docs/STATUS.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/STATUS.md) has the numbers as of the last release. Work in
progress lands on `gpullela/dev` first; its
[STATUS.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/STATUS.md)
is the live view, with every task of phase 5, phase 4 and the shared tracks
marked done, in progress, ready or waiting in its
[Progress](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/STATUS.md#progress)
section.

## Status

rcad is experimental. What works today, checked against independent
references: bodies built and checked through Euler operators, exact
orientation and coincidence, analytic and NURBS geometry, fitting splines to
points, surfaces from curves, extruded bodies from a profile with any holes,
revolved bodies from a profile without holes, lofted and swept bodies, and the
union, intersection and subtraction of solids of planes and cylinders that cross
cleanly. Coded but checked only against rcad itself: saving and loading. STEP
support has been removed and is not on the current roadmap. Not yet: booleans of
shapes that touch or share a face or have other surfaces, revolved bodies from a
profile with holes, a feature tree and tessellation.

Current focus: phase 5, booleans, and next shapes that touch or share a face.

<p align="center">
  <a href="https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/PROGRESS.md"><img src="https://raw.githubusercontent.com/oakprow-labs/rcad-kernel/main/docs/progress/score.svg" alt="Progress score, from docs/PROGRESS.md"></a>
</p>

<p align="center">
  <a href="https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/PROGRESS.md">
    <picture>
      <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/oakprow-labs/rcad-kernel/main/docs/progress/map-light.svg">
      <img src="https://raw.githubusercontent.com/oakprow-labs/rcad-kernel/main/docs/progress/map-dark.svg" alt="Progress map: one tile per feature of docs/PROGRESS.md, coloured by state" width="900">
    </picture>
  </a>
</p>

Each tile is one feature of [docs/PROGRESS.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/PROGRESS.md), and each
area gets the same space, as it does in the score. Dark green is verified
against an independent reference, pale green coded but checked only against
rcad itself, orange partial, red known wrong answers, grey missing. An area's
state comes from its score: Works from 85%, Mostly works from 60%, Partial
below that, Missing at 0.

| Area | State | Notes |
|---|---|---|
| Geometry | Works | Lines, circles, ellipses, planes, cylinders, cones, spheres and tori, their nearest points, and closed-form p-curves |
| B-rep | Works | Euler operators, `validate()`, removing faces, capping, inverting, sheets with one side |
| Exact tests, area, volume | Works | Exact predicates and winding. Area and volume are checked on planes, cylinders, cones, spheres, tori and spline faces |
| Saving and loading | Partial | Records and JSON for bodies and every shape. Checked only against rcad's own writer; loading does not check winding |
| NURBS | Works | Curves and surfaces: evaluation, derivatives, knot insertion and removal, splitting and joining |
| Fitting | Mostly works | Curves and surfaces to a tolerance. Very uneven or near-duplicate points can fit badly, as a corpus of hard inputs records |
| Construction | Works | Extruded, revolved, lofted and swept surfaces, profiles and path frames. Extruded, revolved, lofted and swept bodies are built, the revolved ones from a profile without holes |
| Booleans | Partial | Union, intersection and subtraction of solids of planes and cylinders that cross cleanly. Solids that only touch at points or along straight edges are answered. Shared faces, leaning edges on a cylinder, curved contacts, near misses, other surfaces and closed cavities are refused |
| Feature tree | Missing | Phase 6, not yet planned in detail |
| Tessellation | Missing | Phase 7, not yet planned in detail |

[docs/PROGRESS.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/PROGRESS.md) gives the evidence for every tile, how
the score is weighted, and the known gaps.

## A first body

Start a face, then add an edge. On a plane, a straight edge's p-curve is a
straight line in the plane's `(u, v)` space, with the same parameter.

```rust
use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use std::sync::Arc;
use rcad_topology::{Body, Corner, EdgeGeometry, IdSource};

let t = Tolerance::default(); // 1e-5 mm, 1e-11 rad

// The plane z = 0, 20 mm square, with u along x and v along y.
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let side = ParameterRange::new(-10.0, 10.0)?;
let plane = Arc::new(Plane::new(frame, side, side, t)?);

// MVFS: a shell of one face, bounded by a single vertex.
let mut body = Body::new(IdSource::new());
let lone = body.make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane)?;

// MEV: an edge 5 mm along x to a new vertex.
let end = Point3::new(5.0, 0.0, 0.0);
let pcurve = Arc::new(Line2::new(
    Point2::new(0.0, 0.0),
    Vector2::new(1.0, 0.0),
    ParameterRange::new(0.0, 5.0)?,
)?);
body.make_edge_vertex(
    Corner::LoneVertex(lone),
    end,
    EdgeGeometry {
        curve: Arc::new(Line::between(Point3::new(0.0, 0.0, 0.0), end, t)?),
        along: pcurve.clone(),
        against: pcurve,
    },
)?;

assert_eq!((body.vertices().len(), body.edges().len(), body.faces().len()), (2, 1, 1));
assert!(body.validate_structure(t).is_ok()); // one edge: no area to wind yet
# Ok::<(), Box<dyn std::error::Error>>(())
```

The package of `topology` is `rcad-topology`. The other two keep a short name
inside this repository, where the block is built: a project that depends on
`rcad-geometry` and `rcad-numeric` writes `rcad_geometry` and `rcad_numeric`.

This block runs as a doctest, so it can't drift from the API. The
[usage guide](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/usage.md) carries on from here and closes a square with
MEF.

## Try the examples

These need a checkout of this repository: the `rcad-topology` package leaves
out `make_bodies` and the test support it builds its bodies with.

Build a square sheet, a box and a cylinder, and write each as JSON:

```bash
cargo run -p rcad-topology --features serde --example make_bodies -- out
```

Load the box and split a face along its diagonal:

```bash
cargo run -p rcad-topology --features serde --example modify -- crates/topology/examples/data/box.json out/split.json
```

```text
before: 8 vertices, 12 edges, 6 faces
after:  8 vertices, 13 edges, 7 faces
validation passed
wrote out/split.json
```

The JSON is a debug format, readable and diffable. Shortened, the sheet's
starts:

```text
{
  "last_id": 21,
  "vertices": [
    { "id": 1, "position": { "x": 0.0, "y": 0.0, "z": 0.0 }, "outgoing": 6 },
    ...
```

## How it fits together

```mermaid
flowchart LR
    numeric["<b>numeric</b><br/>Tolerance<br/>orient2d, orient3d"]
    geometry["<b>geometry</b><br/>Line, Circle, Ellipse, Plane, Cylinder, Cone, Sphere, Torus<br/>p-curves: Line2, Circle2, Ellipse2"]
    records["<b>records</b><br/>CurveRecord, SurfaceRecord<br/>saved form of each shape, splines too"]
    topology["<b>topology</b><br/>Body, Euler operators<br/>validate(), saving"]
    nurbs["<b>nurbs</b> 🚧<br/>KnotVector, NurbsCurve, NurbsSurface<br/>knot insertion, splitting<br/>lines and circles as splines<br/>p-curves: NurbsCurve2"]
    fit["<b>fit</b> 🚧<br/>interpolation, least squares<br/>approximation to a tolerance<br/>bound between points<br/>shared knots for lofts<br/>surfaces from point grids<br/>Parameterization"]
    construct["<b>construct</b><br/>extruded and revolved surfaces<br/>lofted and swept surfaces<br/>planar profiles<br/>frames along a path"]
    kernel["<b>kernel</b> 🚧<br/>change report<br/>layered, extruded, revolved,<br/>lofted and swept bodies<br/>union, intersection, subtraction"]
    intersect["<b>intersect</b> 🚧<br/>curves with planes and cylinders<br/>planes with planes and cylinders<br/>cylinders with cylinders<br/>curves with curves"]
    checks["<b>shape-checks</b><br/>test support, never published"]
    bodies["<b>test-bodies</b><br/>test support, never published"]
    numeric --> geometry --> records --> topology
    geometry --> nurbs --> fit
    nurbs --> records
    geometry --> fit
    fit --> intersect
    fit --> construct
    topology --> kernel
    construct --> kernel
    intersect --> kernel
    geometry --> checks
    checks -.->|tests only| nurbs
    checks -.->|tests only| geometry
    nurbs -.->|tests only| topology
    fit -.->|tests only| topology
    topology --> bodies
    bodies -.->|tests only| topology
```

An arrow from a crate means the other uses it. Where a chain of arrows already
joins two crates, a direct one is left out.

| Crate | Holds |
|---|---|
| [`numeric`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/numeric) | Tolerances and orientation predicates |
| [`geometry`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/geometry) | Points, vectors, curves, surfaces and p-curves. Curvature at a point, and the gap, normal angle and curvature mismatch along a shared boundary |
| [`records`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/records) | The saved form of each curve, surface and p-curve, spline curves included |
| [`nurbs`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/nurbs) 🚧 | Knot vectors, and NURBS curves, surfaces and p-curves with de Boor evaluation, derivatives and knot insertion. Splitting, reversing, joining and restarting of curves, knot removal within a bound, and finding and cutting curves and surfaces at their creases. Splitting a surface at a `u` or `v`. The curves of a surface at constant `u` or `v`. Lines and circles as splines, with the map to the circle's angle |
| [`fit`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/fit) 🚧 | Fitting splines to points: curves through every point, and least-squares curves on given knots, with the parameters, solver and checks they use. Curves fitted to a tolerance, with knots added where they are needed. A bound on a curve's distance from the chords between its data points. Several curves on one knot vector, for lofts. Surfaces from a grid of points, on given knots or to a tolerance. P-curves fitted at their edge's parameter, with a bound on the 3D error, on planes, cylinders, cones, spheres, tori and splines |
| [`construct`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/construct) | Surfaces from curves. A line, circle or spline pushed along a direction gives a plane, a cylinder or a spline surface, with the map from the profile's parameter and distance to the surface's `(u, v)`. A line, circle or spline turned about an axis, up to a full turn, gives a surface of revolution. Frames along a path, rotation-minimising or Frenet, from samples fixed by the path and the tolerance. Planar profiles: an outer loop and holes in one plane, each curve with its p-curve, turned the right way round |
| [`shape-checks`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/shape-checks) | Test support: checks that a curve or surface keeps its contract. Used by other crates' tests |
| [`test-bodies`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/test-bodies) | Test support: small solids with known counts, area and volume, and an independent measure of a body. Used by other crates' tests |
| [`intersect`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/intersect) 🚧 | Where a line, circle, ellipse or spline meets a plane or a cylinder, where two planes, a plane and a cylinder, or two cylinders meet (some that only touch are refused), and where two curves on one plane or cylinder meet |
| [`topology`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/topology) | Bodies, Euler operators, removing faces and capping a boundary, inverting a body, validation and saving |
| [`kernel`](https://github.com/oakprow-labs/rcad-kernel/tree/main/crates/kernel) 🚧 | Operations that build bodies. It extrudes a planar profile, with any holes, into a solid or a sheet, turns one without holes about an axis, part of the way or all of it, lofts and sweeps profiles into solids and sheets, and builds layered solids and sheets from rings of given geometry. The sides of a turned profile are planes, cylinders, cones, spheres, tori and splines. It has the change report that each operation returns, with its checker and a join of two steps. `boolean` unites, intersects and subtracts two solids of planes and cylinders that cross cleanly. Whether a point is in a face is public too |

The packages are named `rcad-numeric`, `rcad-geometry` and so on, and code
writes `rcad_numeric`, `rcad_geometry`. `shape-checks` and `test-bodies` keep
their names and are never published. Releases go to
[crates.io](https://crates.io/search?q=rcad-). Planned crates: `blend`,
`history`, `tessellate` and `mesh-files`.

## Roadmap

```mermaid
flowchart LR
    p1["Phase 1<br/>structure ✅"] --> p2["Phase 2<br/>exact predicates ✅"]
    p1 --> p3["Phase 3<br/>NURBS and fitting ✅"]
    p1 --> shared["Shared tracks<br/>tolerance, topology, geometry ✅"]
    shared --> p4
    p2 --> p5["Phase 5<br/>Booleans 🚧"]
    p3 --> p4["Phase 4<br/>lofts, sweeps ✅"]
    p4 --> p5
    p5 --> p6["Phase 6<br/>feature tree"]
    p6 --> p7["Phase 7<br/>tessellation"]
```

Phases 1 to 4 are done (✅). Phase 4 builds surfaces from
curves (including lofts and sweeps), planar profiles, path frames, the operator
that makes a hole through a solid, and extruded, revolved, lofted and swept
bodies. The shared tracks are done (✅). Phase 5 has started (🚧): there
is a public boolean for solids of planes and cylinders that cross cleanly, or
only touch at points or along straight edges. Shapes that share a face come
later.
[docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/plan.md) lists every task and what it depends on.

## Building and testing

Use the stable Rust toolchain. CI runs:

```bash
cargo fmt --all --check
```

```bash
cargo clippy --all-targets --all-features -- -D warnings
```

```bash
cargo nextest run --workspace --all-features --profile ci
```

```bash
cargo test --doc --workspace --all-features
```

The tests run with [cargo-nextest](https://nexte.st), which does not run
doctests, so those have their own command. Plain `cargo test` skips the tests
that need the `serde` feature; `cargo test --all-features --workspace` runs
the same tests without nextest. CI runs both commands on Linux, and on macOS,
Windows and 32-bit Linux (i686) split by crate group, so each job builds only
its crates' tests. The macOS jobs run only for changes going into `main`. A
change that only touches prose docs skips the test and build jobs. CI also
builds for `wasm32-unknown-unknown`, `aarch64-unknown-linux-gnu` and
`aarch64-apple-ios`, and runs `cargo deny` on licences, bans and sources.

Once a week, [OpenSSF Scorecard](https://github.com/ossf/scorecard) checks how
the repository on `main` is run: pinned actions, token permissions, branch
rules and the like. Its results stay on GitHub, with the run.

## Contributing and licence

See [CONTRIBUTING.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/CONTRIBUTING.md) and [CLA.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/CLA.md).

Bugs and feature requests go to
[GitHub issues](https://github.com/oakprow-labs/rcad-kernel/issues), and
security problems are reported as [SECURITY.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/SECURITY.md) says.

rcad is open source under the
[GNU Affero General Public License, version 3 only](https://github.com/oakprow-labs/rcad-kernel/blob/main/LICENSE)
(`AGPL-3.0-only`). In short, anyone may use, change and share it, including
commercially. A program that includes it and is shared, or a modified version
that people use over a network, must offer its source code under the same
licence. The licence text decides; this summary does not change it.
[NOTICE](https://github.com/oakprow-labs/rcad-kernel/blob/main/NOTICE) holds the copyright notice.

Companies that need terms other than the AGPL can get in touch at
<helm@tiphyslabs.com>.

Earlier commits and releases keep the licence they were published under: the
Apache License 2.0; later the
[Apache License 2.0 with Anti-Hypocrite Exclusion](https://github.com/oakprow-labs/rcad-kernel/blob/86e37829d39e221e08af99b5f9d9eb23850772cf/LICENSE);
and later the
[PolyForm Shield License 1.0.0](https://github.com/oakprow-labs/rcad-kernel/blob/v0.7.0/LICENSE).

[docs/STATUS.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/STATUS.md) is the source of truth for progress by
release, and [docs/PROGRESS.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/docs/PROGRESS.md) for what each feature does
and how it is checked. A pull request that claims something works shows the
proof, as CONTRIBUTING.md asks. Agents working here read STATUS.md before
starting, and update it in every pull request into `main`.

---

Oakprow™ is the software arm of [Tiphys Labs™](https://github.com/tiphyslabs). See [TRADEMARKS.md](https://github.com/oakprow-labs/rcad-kernel/blob/main/TRADEMARKS.md).
