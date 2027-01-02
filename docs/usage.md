# Using the kernel

How to build and check a body with rcad as it stands. rcad is experimental and
its API will change. [STATUS.md](STATUS.md) says how far it
has got, and [design.md](design.md) says where it is going.

The Rust code below runs as a doctest of the `topology` crate, so `cargo test`
fails if this guide stops matching the API. The examples for change reports,
extruded bodies, revolved bodies, lofted bodies and swept bodies are marked `text`
here, and run as doctests of `kernel` instead.

## The crates

| Crate | What it holds |
|---|---|
| `rcad-numeric` | `Tolerance`, the linear and angular tolerances every comparison uses, and the exact predicates `orient2d`, `orient3d` and `coincident`, and `compare_dot_sums`, which orders two sums of dot products exactly. |
| `rcad-geometry` | Points and vectors, and curves and surfaces behind the `Curve`, `Curve2` and `Surface` traits: `Line`, `Circle`, `Ellipse`, `Plane`, `Cylinder`, `Cone`, `Sphere` and `Torus` in model space, and the p-curves `Line2`, `Circle2` and `Ellipse2` in a surface's `(u, v)` space. Also `curvature_mismatch`, which compares two surfaces along a boundary, and `tangent_mismatch`, which measures their gap and the angle between their normals. Also `place_loops`, which moves a face's p-curves by whole turns round a periodic surface (see [Where a face lies round a periodic surface](#where-a-face-lies-round-a-periodic-surface)). See [Curvature across a boundary](#curvature-across-a-boundary) and [Position and tangent across a boundary](#position-and-tangent-across-a-boundary). Also `RigidTransform`, a rotation and translation, and `SignedArea`, an area in `(u, v)` with a rounding bound. See [Moving things](#moving-things) and [Signed areas](#signed-areas). |
| `rcad-records` | Plain-data records of curves and surfaces, for saving and loading: `CurveRecord`, `Curve2Record`, `SurfaceRecord`. The shapes in `geometry` and the splines in `nurbs` have one. |
| `rcad-nurbs` | `KnotVector`, and the rational B-spline curves `NurbsCurve` (a `Curve`) and `NurbsCurve2` (a p-curve, a `Curve2`), with knot insertion, splitting, reversing, joining, restarting and knot removal, creases, lines and circles as splines (`from_line`, `from_circle` and `AngleMap`), and `NurbsSurface` (a `Surface`), with knot insertion, splitting, creases and its curves at constant `u` or `v`. See [NURBS curves](#nurbs-curves-and-p-curves) and [NURBS surfaces](#nurbs-surfaces). |
| `rcad-fit` | Fitting splines to points: `interpolate_curve` through every point, `interpolate_curve_local` through unevenly spaced ones, `least_squares_curve` near points, on given knots, `approximate_curve` within a tolerance of every point, `approximate_curves_shared` for several curves on one knot vector, and `curve_sag_bound`, all also in 2D, `fit_pcurve` for a p-curve at its edge's parameter and `pcurve_error_bound` for how far one is from its curve in space, `grid_parameters`, `least_squares_surface` and `approximate_surface` for a grid of points, and the parts they are made of, `Parameterization` (with `parameters_from_distances`), `BandedLeastSquares` and `check_schoenberg_whitney`. See [Fitting](#fitting). |
| `rcad-construct` | Surfaces from curves. `extrude_line`, `extrude_circle` and `extrude_spline` push a profile along a direction and give a `Plane`, a `Cylinder` or a `NurbsSurface`, with the `ParameterMap` from the profile's parameter and the distance to the surface's `(u, v)`. `revolve_line`, `revolve_circle` and `revolve_spline` turn a profile about an axis: a line gives a `Plane`, a `Cylinder` or a `Cone`, a circle or arc a `Sphere` or a `Torus`, and a spline a `NurbsSurface`, each with a `RevolutionMap` from the profile's parameter and the angle to `(u, v)`. `PathFrames` gives the frame at each parameter of a path, rotation-minimising, along a fixed direction or Frenet. `Profile` is an outer loop and holes of lines, circles and splines in one plane, with each curve's p-curve on the plane, turned the right way round, with its area. `make_compatible` gives curves one domain, degree and knot vector, `ruled_surface` joins two of them with straight lines, `loft` fits a surface through a row of sections, `loft_sections` splits one at its sharp sections, and `loft_with_ends` also sets its tangent and curvature at the first and last. See [Extruding a curve](#extruding-a-curve), [Revolving a curve](#revolving-a-curve), [Frames along a path](#frames-along-a-path), [Planar profiles](#planar-profiles), [Compatible curves and ruled surfaces](#compatible-curves-and-ruled-surfaces), [Lofts](#lofts), [Sharp sections](#sharp-sections) and [Tangent and curvature at a loft's ends](#tangent-and-curvature-at-a-lofts-ends). |
| `rcad-intersect` | `intersect_curve_surface`, which finds where a `Line`, `Circle`, `Ellipse` or `NurbsCurve` crosses or touches a `Plane` or a `Cylinder`, or whether it lies in it. `intersect_curve_curve`, which finds where two lines, circles, ellipses or splines of one plane or cylinder cross or touch, and the stretches along which they run together. Also `intersect_surfaces`, which finds where two `Plane`s, a `Plane` and a `Cylinder`, or, for the pairs it covers, two `Cylinder`s meet. Other kinds of curve or surface give an `IntersectError`. See [Intersecting two surfaces](#intersecting-two-surfaces). |
| `rcad-topology` | `Body`, which owns the vertices, edges, loops, faces and shells, the Euler operators that change it, `invert` and `transform`, `validate()` and `validate_structure()`, and `BodyRecord` for saving and loading. |
| `rcad-kernel` | Operations that build and change whole bodies. It holds `Report`, the change report that the operations return, with its checker and `Report::join`, and `build_layered`, which makes a solid with a cap at each end, or a sheet open at both, of one or more layers between rings of one or more edges, from geometry given to it, and returns its report. `extrude_solid` and `extrude_sheet` push a `Profile` along a vector, and `revolve_solid` turns one about an axis. `loft_solid` and `loft_sheet` go through a row of sections, and `sweep_solid` and `sweep_sheet` carry a profile along a path. `boolean` unites, intersects and subtracts two solids. See [Booleans](#booleans), [Change reports](#change-reports), [Extruded bodies](#extruded-bodies), [Revolved bodies](#revolved-bodies), [Lofted bodies](#lofted-bodies) and [Swept bodies](#swept-bodies). |
| `shape-checks` | Test support: checks that a `Curve` or `Surface` keeps its contract. Never published, and not for use outside tests. |
| `test-bodies` | Test support: builds small solids, a block, a block with a blind hole, a cylinder and half a cylinder, with their counts, area and volume. Never published, and not for use outside tests. |

Code writes a package's name with an underscore: `rcad_topology` for
`rcad-topology`. The examples here are built inside this repository, which
gives the other packages short names as well, so they write `geometry::` where
a project that depends on the packages writes `rcad_geometry::`.

Units are millimetres and radians. `Tolerance::default()` is 1e-5 mm and
1e-11 rad.

## Exact predicates

`orient2d`, `orient3d` and `coincident` decide from the `f64` values they are
given exactly, with no rounding error: a fast filter answers when it is
certain, and exact arithmetic answers otherwise. They return `None` only when
a coordinate is NaN or infinite. Only the coordinates passed in can be wrong,
not the decision made from them.

`orient2d(a, b, c)` is `Sign::Positive` if `a`, `b`, `c` turn anticlockwise,
`Sign::Negative` if clockwise and `Sign::Zero` if they lie on one line.

```rust
use numeric::{Sign, orient2d};

assert_eq!(orient2d([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]), Some(Sign::Positive));
assert_eq!(orient2d([0.0, 0.0], [1.0, 0.0], [0.0, -1.0]), Some(Sign::Negative));
// Exactly collinear, though a rounded determinant is not always zero here.
assert_eq!(orient2d([0.0, 0.0], [1.0, 1.0], [3.0, 3.0]), Some(Sign::Zero));
assert_eq!(orient2d([0.0, 0.0], [1.0, 0.0], [f64::NAN, 1.0]), None);
```

`orient3d(a, b, c, d)` is the same for which side of the plane through `a`,
`b`, `c` the point `d` is on. Positive is the side that `(b - a) × (c - a)`
points to.

### Coincidence

Two points coincide when they are strictly less than the linear tolerance
apart. Exactly a tolerance apart counts as apart. `Point3::coincides_with`
decides it exactly, through `numeric::coincident`, and a point with a
coordinate that is not finite coincides with nothing, itself included.
`Line::between` and `validate()` both decide through it, so one never accepts
points the other rejects.

```rust
use geometry::Point3;
use numeric::Tolerance;

let t = Tolerance::default(); // 1e-5 mm
let origin = Point3::new(0.0, 0.0, 0.0);
// Exactly 1e-5 mm away, as far as `f64` can say: not coincident.
assert!(!origin.coincides_with(Point3::new(t.linear(), 0.0, 0.0), t));
// The next `f64` below it: coincident.
assert!(origin.coincides_with(Point3::new(t.linear().next_down(), 0.0, 0.0), t));
```

Coincidence is not transitive: `a` and `b` can coincide, and `b` and `c`,
without `a` and `c`. `validate()` rejects a vertex that coincides with two
that do not coincide with each other.

A vertex that stores a tolerance (see [Entity tolerance](#entity-tolerance))
has the session's, widened to the stored value if that is larger: its
effective tolerance. Two vertices are compared at the larger of their two
effective tolerances, strictly as above, so a pair exactly that far apart is
apart. It is the larger, not the sum, so with one tolerance throughout nothing
changes. A vertex with a stored value equal to or below the session's acts
exactly as one with none. The rule is symmetric, and it is the same for a
vertex and the end of an edge's curve, at the larger of the vertex's tolerance
and the edge's, which nothing checks yet. An edge's stored value never changes
whether two vertices coincide.

A loose vertex can make a body invalid, or a tight one valid. The transitivity
rule is the same, each pair at its own larger value: a loose vertex that
reaches two tight vertices that are apart from each other is a fault, named at
the loose one. Two loose vertices can be fine where two tight ones would not
be. Among the vertices at fault, `validate()` names the loosest first, and
among equal tolerances the first stored; with one tolerance throughout, that is
the first stored, as before. Vertices at one position with different stored
values are coincident with each other. After loosening a vertex with
`set_vertex_tolerance`, validate again.

```rust
use geometry::{Frame, ParameterRange, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
use std::sync::Arc;
use rcad_topology::{Body, Entity, Fault, IdSource};

let t = Tolerance::default(); // 1e-5 mm
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let side = ParameterRange::new(-1.0, 1.0)?;
let plane: Arc<dyn Surface + Send + Sync> =
    Arc::new(Plane::new(frame, side, side, t)?);

// Three lone vertices in a row, the ends exactly one tolerance apart.
let mut body = Body::new(IdSource::new());
for x in [0.0, 5e-6, t.linear()] {
    body.make_vertex_face_shell(Point3::new(x, 0.0, 0.0), plane.clone())?;
}
let vertices: Vec<_> = body.vertices().iter().map(|(h, _)| h).collect();

// The middle one is coincident with both ends, which are apart: a fault there.
let fault = body.validate_structure(t).unwrap_err();
assert_eq!(fault.fault, Fault::CoincidenceNotTransitive);
assert_eq!(fault.entity, Entity::Vertex(vertices[1]));

// An end loosened to 2e-5: that pair is compared at 2e-5, so the ends coincide.
body.set_vertex_tolerance(vertices[2], Some(2e-5))?;
assert!(body.validate_structure(t).is_ok());

// A loose vertex that reaches two tight ones that are apart is the fault.
let mut body = Body::new(IdSource::new());
for x in [-2e-5, 0.0, 2e-5] {
    body.make_vertex_face_shell(Point3::new(x, 0.0, 0.0), plane.clone())?;
}
let vertices: Vec<_> = body.vertices().iter().map(|(h, _)| h).collect();
assert!(body.validate_structure(t).is_ok());
body.set_vertex_tolerance(vertices[1], Some(3e-5))?;
let fault = body.validate_structure(t).unwrap_err();
assert_eq!(fault.fault, Fault::CoincidenceNotTransitive);
assert_eq!(fault.entity, Entity::Vertex(vertices[1]));
# Ok::<(), Box<dyn std::error::Error>>(())
```

The decision is exact for the coordinates given, but those coordinates are
already rounded. Far from the origin, where neighbouring `f64` values are
farther apart than the tolerance, a gap of one tolerance cannot be stored at
all; see the dynamic range in the docs of `Tolerance`.

### Comparing sums of dot products

`compare_dot_sums(a, b, c)` gives the order of `sum a[j] . b[j]` against
`sum a[j] . c[j]` for lists of 3D vectors, exactly: nothing rounds, overflows
or underflows, so two sums that are equal as real numbers compare `Equal`.
It returns `None` if a value is NaN or infinite, or if the lists differ in
length. `line_up_sections` uses it to compare how far apart two sections
would be, where the sums are the same up to a term that does not depend on
the choice.

```rust
use numeric::compare_dot_sums;
use std::cmp::Ordering;

let a = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
let b = [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]]; // sum 3
let c = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]; // sum 0
assert_eq!(compare_dot_sums(&a, &b, &c), Some(Ordering::Greater));
// 1e300 * 1e300 overflows `f64`; the comparison does not.
let big = [[1e300, 0.0, 0.0]];
assert_eq!(compare_dot_sums(&big, &big, &big), Some(Ordering::Equal));
assert_eq!(compare_dot_sums(&a, &b, &[]), None);
```

## Geometry

Constructors check their input and return `Result<_, GeometryError>`.
Evaluation outside a shape's domain fails, and so does a result too large for
an `f64`: you get `GeometryError::Overflow`, never a point with infinite
coordinates.

```rust
use geometry::{Curve, Line, Point3};
use numeric::Tolerance;

let t = Tolerance::default();
let line = Line::between(Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 4.0, 0.0), t)?;
// A line's parameter is distance from its start, so this one runs over [0, 5].
assert_eq!(line.domain().end(), 5.0);
assert_eq!(line.evaluate(5.0)?, Point3::new(3.0, 4.0, 0.0));
assert!(line.evaluate(6.0).is_err());
# Ok::<(), geometry::GeometryError>(())
```

An `Ellipse` has a frame and two radii, `x_radius` along the frame's x axis and
`y_radius` along its y axis. Either may be the longer, and equal radii are
still an `Ellipse`. Its parameter is the angle `u` of the circle that it
stretches, `origin + x_radius * cos(u) * x_axis + y_radius * sin(u) * y_axis`:
neither arc length, nor the direction of the point from the centre, except at
each quarter turn. A domain of one turn or less is accepted, as for a `Circle`.
Where the radii differ, an arc is refused as too short by the length of an
inscribed polygon, which is under the true length by at most about 0.1%.

An `Ellipse2` is the p-curve of an `Ellipse` on a `Plane`, or of any circle or
ellipse seen through an affine map: `centre + cos(t) * start + sin(t) * quarter`.
`start` and `quarter` need not be perpendicular, and the constructor refuses
them if the angle between them is within the angular tolerance of 0 or pi.
Saving and loading go through `Curve2Record::build(tolerance)`, which passes the
tolerance on.

`Cone::new(frame, radius, half_angle, u_domain, v_domain, tolerance)` is a cone
about the frame's z axis: `radius` is the radius at `v = 0`, `half_angle` is
between the axis and the surface, and `v` is the distance along the axis. The
radius grows with `v`, on one side of the apex only; to narrow upwards, reverse
the frame. A half-angle within the angular tolerance of 0 or of a right angle
is refused as `ConeIsCylinder` or `ConeIsPlane`, since a `Cylinder` or `Plane`
is the right shape for it. The radius may be 0, so a cone can start at its apex.
The normal at the apex, or within the linear tolerance of it, is
`GeometryError::UndefinedNormal`, not a guess.

```rust
use geometry::{Cone, Frame, GeometryError, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;

let t = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
// Radius 2 at v = 0, widening at 45 degrees, from v = 0 to v = 3.
let cone = Cone::new(
    frame,
    2.0,
    std::f64::consts::FRAC_PI_4,
    ParameterRange::new(0.0, std::f64::consts::TAU)?,
    ParameterRange::new(0.0, 3.0)?,
    t,
)?;
assert!((cone.radius_at(3.0)? - 5.0).abs() < 1e-12);
let p = cone.evaluate(0.0, 3.0)?;
assert!((p.x - 5.0).abs() < 1e-12 && p.z == 3.0);

// A cone that starts at its apex has no normal there.
let apex = Cone::new(
    frame,
    0.0,
    std::f64::consts::FRAC_PI_4,
    ParameterRange::new(0.0, std::f64::consts::TAU)?,
    ParameterRange::new(0.0, 3.0)?,
    t,
)?;
assert!(matches!(apex.normal(0.0, 0.0), Err(GeometryError::UndefinedNormal { .. })));
# Ok::<(), geometry::GeometryError>(())
```

`Sphere::new(frame, radius, u_domain, v_domain, tolerance)` is a sphere about the
frame's origin. `u` is the longitude, from the x axis towards the y axis, and `v`
the latitude from the equator towards `+z`, in `[-pi/2, pi/2]`. A `v` domain may end
at a pole and not one float past it: `GeometryError::LatitudeOutOfRange`. The
normal, `(P - centre) / radius`, is `GeometryError::UndefinedNormal` where
`radius * cos(v)` is at most the linear tolerance, which is the poles and a little
way round them. A face whose widest circle of latitude is at most the tolerance is
refused as `ExtentBelowTolerance`, since it has no normal anywhere.

```rust
use geometry::{Frame, GeometryError, ParameterRange, Point3, Sphere, Surface, Vector3};
use numeric::Tolerance;
use std::f64::consts::{FRAC_PI_2, TAU};

let t = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
// A whole sphere of radius 2: pole to pole, and a full turn.
let sphere = Sphere::new(
    frame,
    2.0,
    ParameterRange::new(0.0, TAU)?,
    ParameterRange::new(-FRAC_PI_2, FRAC_PI_2)?,
    t,
)?;
let p = sphere.evaluate(0.0, 0.0)?;
assert!((p.x - 2.0).abs() < 1e-12);
let n = sphere.normal(0.0, 0.0)?;
assert!((n.x - 1.0).abs() < 1e-12);

// There is no normal at the north pole.
assert!(matches!(
    sphere.normal(0.0, FRAC_PI_2),
    Err(GeometryError::UndefinedNormal { .. })
));
// A latitude past it is refused.
assert!(matches!(
    Sphere::new(
        frame,
        2.0,
        ParameterRange::new(0.0, TAU)?,
        ParameterRange::new(0.0, FRAC_PI_2.next_up())?,
        t,
    ),
    Err(GeometryError::LatitudeOutOfRange { .. })
));
# Ok::<(), geometry::GeometryError>(())
```

`Torus::new(frame, major_radius, minor_radius, u_domain, v_domain, tolerance)` is
a torus about the frame's z axis. `u` goes round the ring and `v` round the tube:
`v = 0` is the outermost circle, `v = pi / 2` the top, towards `+z`, and `v = pi`
the innermost circle. The distance from the axis at `v` is `major_radius +
minor_radius * cos(v)`, which `axis_distance(v)` gives. A domain on which it is at
most the linear tolerance is refused as `GeometryError::TorusReachesAxis`, with
the smallest distance, which is negative where the domain crosses the axis. Unlike
the usual extent rule, a distance exactly equal to the tolerance is refused. So the
minor radius may equal or exceed the major one on a domain that stays on the outer
part, such as the rounded end of a shaft, and not on one that reaches the inner
part. The normal is defined everywhere on a torus that is accepted.

```rust
use geometry::{Frame, GeometryError, ParameterRange, Point3, Surface, Torus, Vector3};
use numeric::Tolerance;

let t = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let turn = ParameterRange::FULL_TURN;
// A whole torus, ring radius 5 and tube radius 3: its outermost point is at 8.
let torus = Torus::new(frame, 5.0, 3.0, turn, turn, t)?;
let p = torus.evaluate(0.0, 0.0)?;
assert!((p.x - 8.0).abs() < 1e-12 && p.z == 0.0);
let bounds = torus.bounding_box()?;
assert!((bounds.max().x - 8.0).abs() < 1e-12 && (bounds.max().z - 3.0).abs() < 1e-12);

// The outer part of a fat tube, as the end of a rounded shaft: the tube radius
// 2 is above the ring radius 1, and the domain stays off the axis.
let outer = ParameterRange::new(-1.0, 1.0)?;
assert!(Torus::new(frame, 1.0, 2.0, turn, outer, t).is_ok());

// The whole of it reaches across the axis, and is refused with the distance.
assert_eq!(
    Torus::new(frame, 1.0, 2.0, turn, turn, t),
    Err(GeometryError::TorusReachesAxis { distance: -1.0 })
);
# Ok::<(), geometry::GeometryError>(())
```

### Closed-form p-curves

`closed_form_pcurve(curve, surface, tolerance)` gives the exact p-curve of a
curve lying on a surface, at the curve's own parameter and over its domain,
or `None` where there is no closed form. A line, circle or ellipse on a plane
gives a `Line2`, `Circle2` or `Ellipse2`. A line along a cylinder's axis gives
a `Line2` along `v`, and a circle about the axis a `Line2` along `u`, whose
start angle is rounded to 2^-47 rad so that a closed circle spans exactly one
turn. On a cone, a ruling gives a `Line2` along `v`, its `u` taken from the
end farther from the axis, and a circle about the axis a `Line2` along `u`,
made as on a cylinder. On a sphere, a circle of latitude gives a `Line2` along
`u` at its latitude, made as on a cylinder, and a meridian (a great circle
through the poles) a `Line2` along `v` at its longitude. A meridian is split at
the poles first: one whose domain passes a pole by more than an arc of the
linear tolerance has none. On a torus, a parallel (a circle about the axis)
gives a `Line2` along `u` at its `v`, made as on a cylinder, and a tube circle
(in a plane through the axis, centred on the circle the tube's centre follows)
a `Line2` along `v` at its `u`. A torus has no pole, so a closed tube circle
has a p-curve too. The sphere's and the torus's tests of position use the
angular tolerance, strictly below it. An ellipse cut obliquely from a cylinder
or a cone, any other curve on a cone, and any line, ellipse or other circle on
a sphere or a torus has none: it is fitted. The
curve is not checked to lie on the surface, and the surface's domains are not
read.

```rust
use geometry::{Circle, Curve2, Cylinder, Frame, Line2, ParameterRange, Point3, Vector2, Vector3};
use geometry::closed_form_pcurve;
use numeric::Tolerance;
use std::f64::consts::{PI, TAU};

let t = Tolerance::default();
let z = Vector3::new(0.0, 0.0, 1.0);
let axis = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vector3::new(1.0, 0.0, 0.0), t)?;
let cylinder = Cylinder::new(
    axis,
    2.0,
    ParameterRange::new(-PI, PI)?,
    ParameterRange::new(0.0, 10.0)?,
    t,
)?;
// A rim at height 3, starting a quarter turn round.
let rim_frame = Frame::new(Point3::new(0.0, 0.0, 3.0), z, Vector3::new(0.0, 1.0, 0.0), t)?;
let rim = Circle::new(rim_frame, 2.0, ParameterRange::FULL_TURN, t)?;
let pcurve = closed_form_pcurve(&rim, &cylinder, t).expect("a circle about the axis");
let line = pcurve.as_any().downcast_ref::<Line2>().expect("a line in (u, v)");
assert_eq!(line.velocity(), Vector2::new(1.0, 0.0));
assert_eq!(line.origin().v, 3.0);
let (start, end) = (pcurve.evaluate(0.0)?.u, pcurve.evaluate(TAU)?.u);
assert_eq!(end - start, TAU);
# Ok::<(), geometry::GeometryError>(())
```

### Where a face lies round a periodic surface

A p-curve on a cylinder, cone, sphere or torus has `u` (and on a torus `v`)
only to a whole number of turns. `place_loops(surface, loops, points,
tolerance)` picks the turns, moving the p-curves and lone points in place, so
that each loop is continuous, holes lie within a turn of the outer loop, and a
face that goes right round gets exactly one turn from a point on the 2^-47 rad
grid. It returns a `FaceExtent`, the range each coordinate covers as `u` and `v`
pairs `(low, high)`, not widened. `loops` are lists of `LoopPcurve::new(line,
forwards)`, the first the outer loop; the surface's domains are not read. A
coordinate that is not periodic is only bounded; any other surface is
`SeamError::NotPeriodic`. Two p-curve ends within `slack` of each other
(strictly) are made to meet, where `slack` is the linear tolerance over the
largest distance from the axis that the face reaches (over a torus's tube, over
its minor radius). A face a turn long to within `slack` gets exactly a turn; one
at least `slack` past a turn is left for the surface to refuse.

```rust
use geometry::{Cylinder, Frame, Line2, LoopPcurve, ParameterRange, Point2, Point3, Vector2, Vector3};
use geometry::place_loops;
use numeric::Tolerance;
use std::f64::consts::TAU;

let t = Tolerance::default();
let axis = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let cylinder = Cylinder::new(axis, 2.0, ParameterRange::FULL_TURN, ParameterRange::new(0.0, 3.0)?, t)?;
// The side of a can, each edge on its own turn: the lower rim from u = 1, the
// seam up from a turn higher, the upper rim back, and the seam down.
let line = |u: f64, v: f64, du: f64, dv: f64, len: f64, forwards: bool| -> Result<_, geometry::GeometryError> {
    let line = Line2::new(Point2::new(u, v), Vector2::new(du, dv), ParameterRange::new(0.0, len)?)?;
    Ok(LoopPcurve::new(line, forwards))
};
let mut loops = vec![vec![
    line(1.0, 0.0, 1.0, 0.0, TAU, true)?,
    line(1.0 + TAU + TAU, 0.0, 0.0, 1.0, 3.0, true)?,
    line(1.0 - TAU, 3.0, 1.0, 0.0, TAU, false)?,
    line(1.0, 0.0, 0.0, 1.0, 3.0, false)?,
]];
let extent = place_loops(&cylinder, &mut loops, &mut [], t)?;
assert_eq!(extent.u, (1.0, 1.0 + TAU));
assert_eq!(extent.v, (0.0, 3.0));
assert_eq!(loops[0][1].pcurve.origin().u, 1.0 + TAU);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Nearest point

`Line`, `Plane`, `Circle`, `Ellipse` and `Cylinder` each have `nearest_point`,
which gives the parameters of the point nearest a given one and the distance:
`CurveNearest { parameter, distance }` for a curve, `SurfaceNearest { u, v,
distance }` for a plane or cylinder (the cylinder's takes a `Tolerance`, as does
the circle's and the ellipse's). The result is clamped to the shape's domain,
and an angle is shifted by whole turns into the domain given. Where two feet are
equally near (a point on a circle's or cylinder's axis, at an ellipse's centre,
or on an ellipse's major axis strictly inside its evolute segment) the answer is
`GeometryError::AmbiguousNearest`, with the point; "on the axis" means within the
linear tolerance.

```rust
use geometry::{Line, ParameterRange, Point3, Vector3};
use numeric::Tolerance;

let t = Tolerance::default();
let line = Line::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(1.0, 0.0, 0.0),
    ParameterRange::new(0.0, 10.0)?,
    t,
)?;
let near = line.nearest_point(Point3::new(4.0, 3.0, 0.0))?;
assert_eq!((near.parameter, near.distance), (4.0, 3.0));
// Past the end of the segment, the end is nearest.
let past = line.nearest_point(Point3::new(12.0, 0.0, 0.0))?;
assert_eq!((past.parameter, past.distance), (10.0, 2.0));
# Ok::<(), geometry::GeometryError>(())
```

### Curvature across a boundary

`curvature_mismatch` takes two surfaces that meet along a boundary, and gives
the largest difference between their normal curvatures at sample points, in
1/mm. Each side is a `BoundarySide`: the surface, the boundary as a path in its
parameter space, the side of the path that the surface is used on, and the
scale for the undefined-normal rule. The two paths share one parameter, as the
p-curves of an edge do.

```rust
use geometry::{
    BoundarySide, Cylinder, Frame, Line2, NormalScale, ParameterRange, PathSide, Plane, Point2,
    Point3, Vector2, Vector3, curvature_mismatch,
};
use numeric::Tolerance;

let t = Tolerance::default();
let x = Vector3::new(1.0, 0.0, 0.0);
let z = Vector3::new(0.0, 0.0, 1.0);
let length = ParameterRange::new(0.0, 10.0)?;
let width = ParameterRange::new(-1.0, 1.0)?;

// A cylinder of radius 4, and the plane that touches it along (4, 0, z).
let cylinder = Cylinder::new(Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, t)?, 4.0, width, length, t)?;
let plane = Plane::new(Frame::new(Point3::new(4.0, 0.0, 0.0), x, z, t)?, length, width, t)?;

// That line on each. Both run up, with z as the parameter.
let on_cylinder = Line2::new(Point2::new(0.0, 0.0), Vector2::new(0.0, 1.0), length)?;
let on_plane = Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), length)?;

// The cylinder is used on the side of +u, to the right of its path, and the
// plane on the side of +v, to the left of its path. The plane's v runs
// along -y, so the two carry on from each other.
let a = BoundarySide {
    surface: &cylinder,
    path: &on_cylinder,
    interior: PathSide::Right,
    scale: NormalScale::new(4.0, 4.0, 1.0)?,
};
let b = BoundarySide {
    surface: &plane,
    path: &on_plane,
    interior: PathSide::Left,
    scale: NormalScale::new(4.0, 1.0, 1.0)?,
};
let found = curvature_mismatch(&a, &b, length, 16, t)?;

// Across the line the cylinder bends by 1/4 and the plane not at all.
let worst = found.worst.expect("a normal exists all along this line");
assert!((worst.value - 0.25).abs() < 1e-12);
assert_eq!((found.compared, found.skipped), (16, 0));
# Ok::<(), geometry::GeometryError>(())
```

- **It is a sampled maximum,** so it can be too small. The boundary is cut where
  a path has a break or crosses a break of its surface, and each piece gets the
  given number of samples.
- **It does not check the normals.** Zero is G2 only where the normals match
  too. Two faces of a box give 0 at their edge.
- **`worst` is `None`** where no sample could be compared, as along a side that is
  collapsed to a point. That is not a match.
- **A gap** of the linear tolerance or more is `GeometryError::BoundaryGap`.
- **Rounding sets a floor.** Nearly flat surfaces far from the origin do not give
  exactly 0: allow about `1e-15 * (distance from the origin + size) / size^2`, with
  `size` the patch's.

`NormalCurvatures` gives the curvatures of one surface at one point, along a
direction, across it, and the twist.

### Position and tangent across a boundary

`tangent_mismatch` takes the same two `BoundarySide`s and samples them the same
way, but measures G0 and G1: the largest distance between the two surfaces'
points at one parameter, in mm, and the largest angle between their normals, in
radians. One call gives both, so they come from the same samples.

```rust
use geometry::{
    BoundarySide, Cylinder, Frame, Line2, NormalScale, ParameterRange, PathSide, Plane, Point2,
    Point3, Vector2, Vector3, tangent_mismatch,
};
use numeric::Tolerance;

let t = Tolerance::default();
let x = Vector3::new(1.0, 0.0, 0.0);
let z = Vector3::new(0.0, 0.0, 1.0);
let length = ParameterRange::new(0.0, 10.0)?;
let width = ParameterRange::new(-1.0, 1.0)?;

// A cylinder of radius 4, and a plane through its line (4, 0, z), turned
// about that line by 0.3 radian from the plane that touches it.
let turn: f64 = 0.3;
let cylinder = Cylinder::new(Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, t)?, 4.0, width, length, t)?;
let turned = Vector3::new(turn.cos(), turn.sin(), 0.0);
let plane = Plane::new(Frame::new(Point3::new(4.0, 0.0, 0.0), turned, z, t)?, length, width, t)?;

let on_cylinder = Line2::new(Point2::new(0.0, 0.0), Vector2::new(0.0, 1.0), length)?;
let on_plane = Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), length)?;
let a = BoundarySide {
    surface: &cylinder,
    path: &on_cylinder,
    interior: PathSide::Right,
    scale: NormalScale::new(4.0, 4.0, 1.0)?,
};
let b = BoundarySide {
    surface: &plane,
    path: &on_plane,
    interior: PathSide::Left,
    scale: NormalScale::new(4.0, 1.0, 1.0)?,
};
let found = tangent_mismatch(&a, &b, length, 16, t)?;

// The line is on the axis of the turn, so the surfaces meet all along it.
assert!(found.gap.value < 1e-12);
let angle = found.angle.expect("both normals exist all along this line");
assert!((angle.value - turn).abs() < 1e-12);
assert_eq!((found.compared, found.skipped), (16, 0));
# Ok::<(), geometry::GeometryError>(())
```

- **It is a sampled maximum,** like `curvature_mismatch`, so both numbers can be
  too small.
- **A gap is measured, never an error.** Surfaces that do not meet give the
  distance between them, so that is the answer, not a failure. Paths that run
  opposite ways give a large gap.
- **`angle` is `None`** where no sample had both normals, as at a pole all
  along a collapsed side. That is not a match. A sample where a normal is
  undefined is counted in `skipped` and left out of the angle, but its gap
  still counts.
- **The angle is in `[0, pi]`.** The normals are taken from the sides of the
  paths that the surfaces are used on, so a fold gives pi and not 0.
- **Zero gap with zero angle is G1.** Check the curvature as well for G2.

### Moving things

A `RigidTransform` is a rotation followed by a translation, never a mirror or a
scaling. `RigidTransform::new(frame)` is the map that takes the world frame onto
`frame`; `IDENTITY` leaves everything where it is. `apply_point` rotates and
translates, `apply_vector` only rotates, and `apply_frame` moves a frame and keeps
its axes orthonormal. `a.compose(&b)` gives the transform that applies `b` first and then
`a`, and `inverse` the one that undoes it. The only error is `GeometryError::Overflow`,
for a result too large for an `f64`. Positions pick up rounding along a long
chain of `compose` calls.

```rust
use geometry::{Frame, Point3, RigidTransform, Vector3};
use numeric::Tolerance;

let t = Tolerance::default();
// A frame at (1, 2, 3) whose x axis points along the world y axis.
let frame = Frame::new(
    Point3::new(1.0, 2.0, 3.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(0.0, 1.0, 0.0),
    t,
)?;
let go = RigidTransform::new(frame);
let p = go.apply_point(Point3::new(1.0, 0.0, 0.0))?;
assert!((p.x - 1.0).abs() < 1e-12 && (p.y - 3.0).abs() < 1e-12 && (p.z - 3.0).abs() < 1e-12);
// A vector is only rotated.
let v = go.apply_vector(Vector3::new(1.0, 0.0, 0.0))?;
assert!((v.y - 1.0).abs() < 1e-12 && v.x.abs() < 1e-12);
// The inverse undoes it, up to rounding.
let back = go.inverse()?.apply_point(p)?;
assert!((back.x - 1.0).abs() < 1e-12 && back.y.abs() < 1e-12 && back.z.abs() < 1e-12);
# Ok::<(), geometry::GeometryError>(())
```

`Curve::moved` and `Surface::moved` return the shape moved, as the same type with
the same parameter, domains and breaks, so `moved.evaluate(u)` is the transform
of `shape.evaluate(u)`. P-curves are in the parameters, so they are not moved,
and `Curve2` has no such method. Here too the only error is
`GeometryError::Overflow`.

```rust
use geometry::{Circle, Curve, Frame, ParameterRange, Point3, RigidTransform, Vector3};
use numeric::Tolerance;

let t = Tolerance::default();
let world = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let circle = Circle::new(world, 2.0, ParameterRange::FULL_TURN, t)?;

// A quarter turn about z, then 10 mm along x: the x axis becomes the y axis.
let turn = RigidTransform::new(Frame::new(
    Point3::new(10.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(0.0, 1.0, 0.0),
    t,
)?);
let moved = circle.moved(&turn)?;
// The point at u = 0 was (2, 0, 0).
assert_eq!(moved.evaluate(0.0)?, Point3::new(10.0, 2.0, 0.0));
// Still a circle, with the same radius and domain.
let moved_circle = moved.as_any().downcast_ref::<Circle>().unwrap();
assert_eq!(moved_circle.radius(), 2.0);
assert_eq!(moved_circle.frame().origin(), Point3::new(10.0, 0.0, 0.0));
assert_eq!(moved.domain(), circle.domain());
# Ok::<(), geometry::GeometryError>(())
```

### Signed areas

A `SignedArea` is an area in a surface's `(u, v)` space and a `bound` on how far
rounding can have moved it from the exact area. Positive is anticlockwise, with
`u` to the right and `v` up. The bound covers the arithmetic only, not inputs
that were already a few ulps off. `SignedArea::polygon(&corners)` is the area of
the closed polygon through the corners, `plus` adds two areas and widens the
bound, and `reversed` flips the sign.

`winding()` judges the sign only when the value is larger than the bound, as the
`orient2d` filter does. A value equal to its bound, a NaN or an infinite value
gives `None`: too thin to judge, never a guess.

`Circle2::chord_area()` and `Ellipse2::chord_area()` give the area between an
arc and its chord, positive where the arc bulges to the right of its direction
of travel. Add one to the polygon of a loop's corners for each arc, and the
sum is the area the loop encloses:

```rust
use geometry::{Circle2, ParameterRange, Point2, SignedArea, Vector2, Winding};
use std::f64::consts::PI;

// A half disc of radius 2: the arc from (2, 0) to (-2, 0), and the line back.
let arc = Circle2::new(
    Point2::new(0.0, 0.0),
    Vector2::new(2.0, 0.0),
    Winding::CounterClockwise,
    ParameterRange::new(0.0, PI).unwrap(),
)
.unwrap();
let corners = [Point2::new(2.0, 0.0), Point2::new(-2.0, 0.0)];
let area = SignedArea::polygon(&corners).plus(arc.chord_area());
assert!((area.value() - 2.0 * PI).abs() < 1e-12);
assert_eq!(area.winding(), Some(Winding::CounterClockwise));
```

`NurbsCurve2::chord_area()` does the same for a spline p-curve, cut into Bézier
pieces, and returns a `Result`: `NurbsError::Overflow` if the area is too large
for an `f64`, and `NurbsError::WeightsTooFarApart` if a rational curve's weights
are too far apart to bound. A parabola `(t, 2t(1 - t))` from `(0, 0)` to `(1, 0)`
bulges to the left of its direction of travel, so its area is `-1/3`:

```rust
use geometry::{Point2, Winding};
use nurbs::{KnotVector, NurbsCurve2};

let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
let points = vec![
    Point2::new(0.0, 0.0),
    Point2::new(0.5, 1.0),
    Point2::new(1.0, 0.0),
];
let arch = NurbsCurve2::new(knots, points, vec![1.0; 3]).unwrap();
let area = arch.chord_area().unwrap();
assert!((area.value() + 1.0 / 3.0).abs() < 1e-12);
assert_eq!(area.winding(), Some(Winding::Clockwise));
```

```rust
use geometry::{Point2, SignedArea, Winding};

let square = [
    Point2::new(0.0, 0.0),
    Point2::new(1.0, 0.0),
    Point2::new(1.0, 1.0),
    Point2::new(0.0, 1.0),
];
let area = SignedArea::polygon(&square);
assert_eq!(area.value(), 1.0);
assert_eq!(area.winding(), Some(Winding::CounterClockwise));
assert_eq!(area.reversed().winding(), Some(Winding::Clockwise));
// A bound as large as the value refuses.
assert_eq!(SignedArea::new(1.0, 1.0).winding(), None);
```

## NURBS curves and p-curves

`nurbs` holds rational B-spline curves. `KnotVector::new(degree, knots)` checks
the knots: degree 1 to `MAX_DEGREE` (25), non-decreasing, clamped (the first
and last `degree + 1` knots are equal), and no interior knot repeated more than
`degree` times. A curve is a knot vector with one control point and one
strictly positive weight per basis function. Points are kept as given, not
multiplied by their weights.

`NurbsCurve` is a model-space `Curve`. `NurbsCurve2` is the same curve in a
surface's `(u, v)` space, a p-curve, and is a `Curve2`. They are separate
types, so a p-curve cannot be passed where a model-space curve is expected.
Both list every distinct interior knot as a break, with one-sided derivatives
on each side of it.

```rust
use geometry::{Curve, Curve2, Point2, Point3};
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2};

// A quarter of the unit circle: a rational quadratic with one span.
let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
let quarter = NurbsCurve::new(
    knots,
    vec![
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ],
    vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
)?;
let p = quarter.point_at(0.5)?;
assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-15);
// Through the trait it can be an edge's curve. Outside the domain it fails.
assert!(quarter.evaluate(2.0).is_err());
assert!(Curve::breaks(&quarter).is_empty());

// A p-curve: from (0, 0) to (2, 0), bulging up in v.
let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
let pcurve = NurbsCurve2::new(
    knots,
    vec![Point2::new(0.0, 0.0), Point2::new(1.0, 2.0), Point2::new(2.0, 0.0)],
    vec![1.0; 3],
)?;
assert_eq!(pcurve.point_at(0.5)?, Point2::new(1.0, 1.0));
# Ok::<(), Box<dyn std::error::Error>>(())
```

A curve with a zero or negative weight, or the wrong number of points, is
refused with a `NurbsError`.

Both can be held by a `Body`, as `Arc<dyn Curve>` or `Arc<dyn Curve2>`.
`validate()` judges the winding of a loop with NURBS p-curves by its area (see
[Checking a body](#checking-a-body)). Both have records, so a body that holds
one can be saved (see [Saving and loading](#saving-and-loading)).

### Inserting knots

`insert_knot(u, times)` returns the same curve with `u` added to its knots
`times` times, and `times` more control points to describe it. The shape,
parameter and derivatives stay as they were, to within rounding. `u` must be
strictly inside the domain, and a knot can be there at most `degree` times.
The new knot is a break.

```rust
use geometry::{Curve2, Point2};
use nurbs::{KnotVector, NurbsCurve2};

let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
let pcurve = NurbsCurve2::new(
    knots,
    vec![Point2::new(0.0, 0.0), Point2::new(1.0, 2.0), Point2::new(2.0, 0.0)],
    vec![1.0; 3],
)?;
let finer = pcurve.insert_knot(0.25, 1)?;
assert_eq!(finer.control_points().len(), 4);
assert_eq!(Curve2::breaks(&finer), vec![0.25]);
let (a, b) = (pcurve.point_at(0.6)?, finer.point_at(0.6)?);
assert!((a.u - b.u).abs() < 1e-14 && (a.v - b.v).abs() < 1e-14);
// An end of the domain is not inside it, and 0.25 is there once already,
// so twice more would make three, above the degree.
assert!(pcurve.insert_knot(0.0, 1).is_err());
assert!(finer.insert_knot(0.25, 2).is_err());
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Splitting, restricting and unclamped knots

- `split(u)` returns the parts before and after `u`. They share the control
  point at `u` exactly.
- `restrict(range)` returns the part over `range`. There is no separate trim:
  the result's own domain is the range.
- `from_unclamped(degree, knots, points, weights)` makes a curve from any
  non-decreasing knots, such as uniform or periodic ones, which
  `KnotVector::new` refuses.

All three keep the parameter, so a piece has the same point at the same `u` as
the whole curve, to within rounding.

```rust
use geometry::{ParameterRange, Point3};
use nurbs::NurbsCurve;

// A uniform cubic: defined from knot 3 to knot 5.
let curve = NurbsCurve::from_unclamped(
    3,
    (0..9).map(f64::from).collect(),
    vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 2.0, 0.0),
        Point3::new(3.0, 2.0, 0.0),
        Point3::new(4.0, 0.0, 0.0),
        Point3::new(6.0, 0.0, 0.0),
    ],
    vec![1.0; 5],
)?;
assert_eq!(curve.domain(), ParameterRange::new(3.0, 5.0)?);

let (before, after) = curve.split(4.5)?;
assert_eq!(before.control_points().last(), after.control_points().first());
let middle = curve.restrict(ParameterRange::new(3.5, 4.5)?)?;
let gap = (middle.point_at(4.0)? - curve.point_at(4.0)?).length();
assert!(gap < 1e-14);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Lines and circles as splines

`NurbsCurve::from_line` and `NurbsCurve::from_circle` give the spline with the
same points and the same domain. For an edge on a planar face, use
`from_line_on_plane` or `from_circle_on_plane`, which also give the p-curve.
It has the curve's knots and weights, and the same point at each parameter.

A line keeps its parameter. A circle's spline does not have the angle as its
parameter, since no rational curve can. `AngleMap` gives one from the other.
They agree where arcs meet and in the middle of each arc, and differ by at most
0.0161 rad elsewhere.

```rust
use geometry::{Circle, Curve, Frame, ParameterRange, Point3, Vector3};
use nurbs::{AngleMap, NurbsCurve};
use numeric::Tolerance;

let tolerance = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    tolerance,
)?;
let circle = Circle::new(frame, 50.0, ParameterRange::new(0.0, 3.0)?, tolerance)?;
let (curve, pcurve) = NurbsCurve::from_circle_on_plane(&circle, &frame, tolerance)?;

// 3 rad is more than a quarter turn and less than two, so there are two arcs.
let map = AngleMap::from_circle(&circle);
assert_eq!(map.joins(), [0.0, 1.5, 3.0]);
assert_eq!(map.angle_at(1.5)?, 1.5);

// Between joins, the spline's point at 0.3 is the circle's at another angle.
let point = curve.point_at(0.3)?;
let angle = map.angle_at(0.3)?;
assert!((point - circle.evaluate(angle)?).length() < 1e-12);
assert!((point - circle.evaluate(0.3)?).length() > 0.5);
assert!((map.parameter_at(angle)? - 0.3).abs() < 1e-14);

// This plane is the model's xy plane, so the p-curve's (u, v) is (x, y).
let flat = pcurve.point_at(0.3)?;
assert!((flat.u - point.x).abs() < 1e-12 && (flat.v - point.y).abs() < 1e-12);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Reversing a curve

`reversed()` runs a curve or p-curve the other way over the same domain
`[a, b]`: the new curve at `t` is the old one at `a + b - t`. The end knots are
copied; every other knot `k` becomes `(a + b) - k`, rounded. Two knots so close
that rounding would swap or merge them give `NurbsError::KnotsCollide`.

### Joining two curves

`first.join(&next, tolerance)` makes one curve of two of the same degree whose
ends meet: `next`'s start must be closer than `tolerance.linear()` to
`first`'s end, or the call gives `NurbsError::JoinGap` with the distance. The
result keeps `first`'s parameter and moves `next`'s to follow it; the join
point is `first`'s, and `next`'s weights are scaled to meet it. A p-curve has
no tolerance: `NurbsCurve2::join` needs the two points to be equal.

### Moving the start of a closed curve

`curve.with_start(start, tolerance)` gives the same closed curve starting at
the point now at `start`, over the same domain. It is a split at `start` and a
join the other way round, so the old start stays as a knot of multiplicity
`degree`. It is refused if the ends are not within `tolerance.linear()`
(`NotClosed`), or if the curve has a corner at its old start of at least
`tolerance.angular()` (`Crease`), since that corner would then be inside the
curve. A `start` at either end of the domain gives an exact copy.

### Removing knots

`remove_knot(u, times, max_error)` takes the knot `u` out up to `times` times,
as many as keep the curve within `max_error` of the original at every
parameter. It returns the new curve and a `KnotRemoval`: how many copies came
out, and a bound on the change, which is a distance for weighted curves too.
The bound includes a small allowance for rounding, so a limit of 0 removes
nothing. `f64::INFINITY` removes every copy that can come out. Nothing coming
out is not an error. Only a `u` outside the domain, or a negative or NaN limit,
is. Many copies at a high degree lose digits, and the bound says so.

```rust
use geometry::{Curve2, Point2};
use nurbs::{KnotVector, NurbsCurve2};

let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
let pcurve = NurbsCurve2::new(
    knots,
    vec![Point2::new(0.0, 0.0), Point2::new(1.0, 2.0), Point2::new(2.0, 0.0)],
    vec![1.0; 3],
)?;
// A knot that was just inserted comes out again, with a tiny bound.
let finer = pcurve.insert_knot(0.25, 1)?;
let (back, removal) = finer.remove_knot(0.25, 1, 1e-9)?;
assert_eq!(removal.removed, 1);
assert!(removal.bound < 1e-9);
assert_eq!(back.control_points().len(), 3);
// A knot that is a real feature stays unless the limit allows it.
let bent = NurbsCurve2::new(
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0])?,
    vec![Point2::new(0.0, 0.0), Point2::new(1.0, 1.0), Point2::new(2.0, 0.0)],
    vec![1.0; 3],
)?;
assert_eq!(bent.remove_knot(1.0, 1, 0.5)?.1.removed, 0);
assert_eq!(bent.remove_knot(1.0, 1, 1.5)?.1.removed, 1);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Raising the degree

`elevate_degree()` gives the same curve with the degree one higher, and a
`DegreeElevation` with a bound on the change. Each distinct interior knot is
there once more, so the continuity is kept, and the domain, the end points and
the end weights are kept exactly. It fails with `InvalidDegree` if the new
degree would be above `MAX_DEGREE`, with `WeightsTooFarApart` if the weights
span too wide a range, and with `ElevationFailed` if rounding stops an added
copy of a knot from coming out again. The route splits the curve into Bezier
pieces, raises each and takes the added knots out again, so the bound grows
with the degree and the number of interior knots: about 1e-4 of the curve's
size at degree 8 with 10 knots, and large, or `ElevationFailed` with uneven
weights, at degree 12 and above with several knots. Read the bound, and raise
by one degree at a time, adding the bounds.

```rust
use geometry::{Curve2, Point2};
use nurbs::{KnotVector, NurbsCurve2};

let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0])?;
let polyline = NurbsCurve2::new(
    knots,
    vec![Point2::new(0.0, 0.0), Point2::new(1.0, 1.0), Point2::new(2.0, 0.0)],
    vec![1.0; 3],
)?;
let (quadratic, elevation) = polyline.elevate_degree()?;
assert_eq!(quadratic.knots().degree(), 2);
assert!(elevation.bound < 1e-12);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Bounding the derivatives

`derivative_bounds()`, on a curve or a p-curve, gives five numbers: entry 0 is
at least the curve's distance from the origin, and entry `k` at least the length
of its `k`-th derivative, for `k` from 1 to 4. They hold over the whole domain,
on both sides of a break, and come from the control points, so nothing is
sampled. With them, a few samples can prove something about every point between
them.

With equal weights the bounds are usually close to the largest derivatives. With
uneven weights they are looser, and more so at each order: on a quarter circle
the second is 3.3 times the largest second derivative, and the fourth 9.5 times.
They hold to rounding. Weights so far apart that a bound is above `f64::MAX`
give `NurbsError::Overflow`.

```rust
use geometry::Point2;
use nurbs::{KnotVector, NurbsCurve2};

let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
let pcurve = NurbsCurve2::new(
    knots,
    vec![Point2::new(0.0, 0.0), Point2::new(1.0, 2.0), Point2::new(2.0, 0.0)],
    vec![1.0; 3],
)?;
let [_, first, second, third, _] = pcurve.derivative_bounds()?;
assert!((first - 20.0_f64.sqrt()).abs() < 1e-12);
assert_eq!((second, third), (8.0, 0.0));

// Over a step h, a curve is within h^2/8 times its second derivative of the
// chord. The chord from t = 0 to t = 1 is on v = 0, and the curve reaches v = 1.
let step = 1.0;
assert_eq!(step * step / 8.0 * second, pcurve.point_at(0.5)?.v);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Creases

`find_creases(&curve, crease_angle, tolerance)` lists the breaks of a curve,
ascending, where the tangents on the two sides meet at `crease_angle` or more,
each as a `Crease { parameter, angle }`. An angle strictly under the crease
angle is smooth; at it, or over it, is a crease; a full reversal (pi) is a
crease at every valid angle. The crease angle is a plain `f64` in `(0, pi]`
(`CreaseError::InvalidAngle` otherwise), usually `tolerance.angular()`.
`curve.split_at_creases(crease_angle, tolerance)` cuts the curve there and
returns the pieces in order, each over its own part of the original parameter.
`angle_between(a, b)` and `break_angle(&curve, u, tolerance)` give the angle
itself, accurate near 0 and near pi.

Only the breaks a curve lists are tested, so a cusp inside one polynomial piece
is not found; a knot at the cusp makes it a break. Rounding in stored control
points can make a smooth join look creased at the default angle, for example a
small circle far from the origin: such data needs a larger crease angle.

```rust
use geometry::Point3;
use nurbs::{KnotVector, NurbsCurve, find_creases};
use numeric::Tolerance;

// An L: two straight spans meeting at a right angle.
let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0])?;
let corner = NurbsCurve::new(
    knots,
    vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ],
    vec![1.0; 3],
)?;
let tol = Tolerance::default();
let creases = find_creases(&corner, tol.angular(), tol)?;
assert_eq!(creases.len(), 1);
assert_eq!(creases[0].parameter, 1.0);
assert_eq!(corner.split_at_creases(tol.angular(), tol)?.len(), 2);
# Ok::<(), Box<dyn std::error::Error>>(())
```

For a surface, `find_surface_creases(&surface, crease_angle, &scale, tolerance)`
tests its `u` and `v` break lines. A line is sampled 8 times per span between
the breaks of the other parameter (`CREASE_SAMPLES_PER_SPAN`), and the angle
is the largest between the unit normals on the two sides; a crease that falls
between samples is not seen. It is the normals that count, so a break that only
shears the parameters of a smooth surface is no crease. A sample whose normal
is undefined (`scale` and `tolerance.linear()` decide, as for a surface's
normal) is left out and counted in `skipped`. Each `SurfaceCrease` names the
direction, the parameter of the line, the angle, and where along it the angle
was first met.

`surface.split_at_creases(crease_angle, &scale, tolerance)` cuts along every
crease it finds, and returns `out[i][j]`: strip `i` in `u`, piece `j` of it in
`v`. A crease that covers only part of its line cuts along the whole line, so
that every piece is a rectangle in the parameters. `split_at_u(u)` and
`split_at_v(v)` make one cut, and the two parts share a row of control points.

## NURBS surfaces

`NurbsSurface` is a rational tensor-product B-spline surface in model space,
with its own knot vector in `u` and in `v`. Give it the two knot vectors, the
control net and one strictly positive weight per control point. Point `(i, j)`
is at index `i * nv + j`, so `v` runs fastest. Only the number of points is
checked, so a net given with `u` and `v` exchanged is not noticed. Weights of
any positive finite size work.

It is a `Surface`: every distinct interior knot is a break, partials of any
order up to 16 are available, and the bounding box is the box of the control
points. `normal` is the unit vector along `S_u x S_v`. Where either partial is
zero, or the two are nearly parallel, it fails with `UndefinedNormal`. That is
a statement about the numbers, not a modelling decision: whether a face is
degenerate within a tolerance is `checked_normal`.

```rust
use geometry::{Point3, Surface, Vector3};
use nurbs::{KnotVector, NurbsSurface};

// A quarter cylinder of radius 1 and height 2: a quarter circle in u,
// a straight line in v.
let u_knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
let v_knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
let w = std::f64::consts::FRAC_1_SQRT_2;
let cylinder = NurbsSurface::new(
    u_knots,
    v_knots,
    vec![
        Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0),
        Point3::new(1.0, 1.0, 0.0), Point3::new(1.0, 1.0, 2.0),
        Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 1.0, 2.0),
    ],
    vec![1.0, 1.0, w, w, 1.0, 1.0],
)?;

// The corners are control points, and the middle is on the cylinder.
assert_eq!(cylinder.point_at(0.0, 1.0)?, Point3::new(1.0, 0.0, 2.0));
let p = cylinder.point_at(0.5, 0.5)?;
assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-15);
assert!((p.z - 1.0).abs() < 1e-15);

// The normal at u = 0 points away from the axis.
let n = cylinder.normal(0.0, 0.5)?;
assert!((n - Vector3::new(1.0, 0.0, 0.0)).length() < 1e-15);

// S_v is the line's direction, 2 along z.
let d = cylinder.derivatives(0.5, 0.5, 1)?;
assert!((d.get(0, 1).unwrap() - Vector3::new(0.0, 0.0, 2.0)).length() < 1e-15);
// Outside the domain it fails.
assert!(cylinder.point_at(1.5, 0.0).is_err());
# Ok::<(), Box<dyn std::error::Error>>(())
```

A `NurbsSurface` can be a face's surface in a `Body`, and has a record, so the
body can be saved (see [Saving and loading](#saving-and-loading)). `export_body`
cannot write it yet.

### Knots and curves of a surface

`insert_knot_u(u, times)` returns the same surface with `u` added to its `u`
knots `times` times, and as many more rows of control points. The shape,
parameters and partials stay as they were, to within rounding. As for a curve,
`u` must be strictly inside the domain, and a knot can be there at most as many
times as the degree. `insert_knot_v` does the same in `v`.

`curve_at_u(u)` is the curve `v -> S(u, v)`, a `NurbsCurve` with the surface's
`v` knots, and `curve_at_v(v)` is the curve `u -> S(u, v)`. The ends of the
domain are allowed, and give the side of the control net bit for bit. A side
that is collapsed to a point gives a curve that stays at that point.

```rust
use geometry::Point3;
use nurbs::{KnotVector, NurbsSurface};

// The quarter cylinder again: radius 1, height 2.
let w = std::f64::consts::FRAC_1_SQRT_2;
let cylinder = NurbsSurface::new(
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?,
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
    vec![
        Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0),
        Point3::new(1.0, 1.0, 0.0), Point3::new(1.0, 1.0, 2.0),
        Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 1.0, 2.0),
    ],
    vec![1.0, 1.0, w, w, 1.0, 1.0],
)?;

// One more row of two control points, and the same surface.
let finer = cylinder.insert_knot_u(0.25, 1)?;
assert_eq!(finer.control_points().len(), 8);
assert_eq!(finer.v_knots(), cylinder.v_knots());
let (a, b) = (cylinder.point_at(0.6, 0.5)?, finer.point_at(0.6, 0.5)?);
assert!((a - b).length() < 1e-14);

// Halfway up is a quarter circle in the plane z = 1.
let arc = cylinder.curve_at_v(0.5)?;
assert_eq!(arc.knots(), cylinder.u_knots());
let p = arc.point_at(0.3)?;
assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-14);
assert!((p.z - 1.0).abs() < 1e-14);

// At an end of the domain it is the side of the net.
let side = cylinder.curve_at_u(0.0)?;
assert_eq!(side.control_points(), &cylinder.control_points()[..2]);

// A knot cannot go in at an end, and a curve cannot be outside.
assert!(cylinder.insert_knot_u(0.0, 1).is_err());
assert!(cylinder.curve_at_u(1.5).is_err());
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Bounding the partial derivatives

`derivative_bounds()` does for a surface what it does for a curve
([above](#bounding-the-derivatives)). Entry `[0][0]` is at least the surface's
distance from the origin, and entry `[i][j]` at least the length of the partial
taken `i` times in `u` and `j` times in `v`, for `i` and `j` from 0 to 4 each.
They hold over the whole domain and on every side of a break.

Uneven weights loosen them more than they do on a curve. On an octant of a
sphere, as one patch, the bounds on `S_u` and `S_v` are 2.7 times the largest,
and those on the fourth partials 29 to 74 times. A mixed partial that is 0 can
have a bound above 0.

```rust
use geometry::Point3;
use nurbs::{KnotVector, NurbsSurface};

// (u, v, u v) over [0, 2] by [0, 1].
let surface = NurbsSurface::new(
    KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0])?,
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
    vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 1.0, 2.0),
    ],
    vec![1.0; 4],
)?;
let bounds = surface.derivative_bounds()?;
assert_eq!((bounds[1][1], bounds[2][0]), (1.0, 0.0));

// A step in (u, v) moves the point by at most the step in each parameter times
// the bound on the partial in it.
let (from, to) = (surface.point_at(1.0, 0.5)?, surface.point_at(1.25, 0.75)?);
let reach = 0.25 * bounds[1][0] + 0.25 * bounds[0][1];
assert!((to - from).length() <= reach);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Intersecting two surfaces

`intersect::intersect_surfaces(first, second, tolerance)` takes the two
surfaces as the patches their domains cover, and returns a
`SurfaceIntersection`: `Empty`, `Coincident` with its facing and deviation,
or `Found` with curves, each with its p-curve on both surfaces and its error,
and isolated points.

It is solved for two planes, for a plane with a cylinder, and for two
cylinders. Two cylinders have closed forms if they are one surface, have
parallel axes, or have equal radii and axes that meet, and fitted curves
otherwise. Of those others, a pair that touches or nearly does is
`IntersectError::SingularIntersection`, never an empty result.

Every rule is a distance against the linear tolerance `T`:

- two planes are one if either patch is everywhere less than `T` from the
  other's plane;
- a plane lies along the axis if a point that moves along the axis by the
  cylinder's height changes its distance from the plane by less than `T`
  (the height must be `T` or more, and the plane under 45 degrees from the
  axis);
- with `g` how much further the plane is from the axis than the radius,
  halfway up the cylinder: nothing if `g >= T`, one touching line if
  `|g| < T`, and two lines if `g <= -T`;
- any other plane crosses the axis. It cuts a circle if its distance changes
  by less than `T` over the cylinder's diameter, and an ellipse if not.

A plane that touches may still cut, by less than `T`, in two lines up to about
`sqrt(2 r T)` to each side of the one touching line, which stands for them. If
they are `T` or more to each side, and one is inside both patches `T` or more
beyond where the touching line is, the result is instead those of the two that
are inside. A cut no deeper than the distances round by (`<=`) is none, and
the touching line is the result however the patches are turned, or `Empty` if
that line is outside a patch, even where a line of the cut is inside both. The
rounding is `64 * f64::EPSILON` times how far the patches reach from the
origin of space, about 3e-10 mm for shapes 10 m out.

The circle is at the height where the plane crosses the axis. A plane just off
square cuts a little above and below that height, so where the cut reaches the
cylinder's end the circle is put at the end rather than dropped. With `a` the
angle between the plane's normal and the axis, the ellipse has radii
`r / cos a` and `r`; on the cylinder its p-curve is a fitted spline, on the
plane it is exact. An ellipse so long that its points round by `T` or more is
`IntersectError::ToleranceNotMet`. A cylinder shorter than `T` with a plane
under 45 degrees from its axis, and a circle or an ellipse on a cylinder of
radius less than `T`, are `IntersectError::UnsupportedSurface`.

Two cylinders are judged in this order:

- they are one surface if either patch is everywhere less than `T` from the
  other's carrier, and the result is `Coincident`. Its facing is that of the
  normals, which point away from the axes: `Same` for one axis, and
  `Opposite` for a patch along the outside of the other cylinder;
- their axes are parallel if they are less than 45 degrees apart and
  `s (h + s d) < T`, with `s` the sine of the angle between them, `h` the
  height of the shorter patch and `d` the larger diameter. With `g` the gap
  between the two circles of the cross-section: nothing if `g >= T`, one
  touching line if `|g| < T`, and two lines if `g <= -T`. A touch that still
  cuts goes by the rules of a plane along the axis, above;
- otherwise, if the radii differ by less than `T`, are `T` or more, and the
  axes, taken as lines, pass less than `T` from each other, two ellipses with
  the mean radius `r`, in the two planes that halve the angle between the
  axes. With `a` that angle their radii are `r / sin(a / 2)` and `r`, and
  `r / cos(a / 2)` and `r`. The two points where they cross are points of
  kind `Crossing` where two curves of the result go through them;
- any other pair, with radii `r <= s` and `h` the distance of the axes taken
  as lines: nothing if `h - r - s >= T`; two closed curves if
  `h + r - s <= -T`, so that every ruling of the thinner cylinder reaches `T`
  or more into the wider; and one closed curve if `h + r - s >= T` and
  `h - r - s <= -T`, so that only some rulings do. In between the pair touches,
  or nearly does, and it could be none, one or two curves:
  `IntersectError::SingularIntersection`. With `r < T` it is
  `IntersectError::UnsupportedSurface`.

The error's `point` is where they touch, halfway between the two surfaces. The
rule is one for the whole cylinders, so that point can be outside the patches.
For axes close to parallel `h` rounds by more than `T`. Then `64 *
f64::EPSILON` times how far the patches reach, over the sine of the angle
between the axes, takes the place of `T` in the rule: about 8.5 `T` for patches
that end 300 m out with axes 1e-4 radians apart.

The two curves are where the rulings of the thinner cylinder enter the wider and
where they leave it, and the one curve is both, joined where it turns back. None
has a closed form, so each is a cubic `NurbsCurve`: one of two is fitted over the
angle on the thinner cylinder, and the one over a parameter `t` that gives the
angle as `middle + half * cos(t)`. Before its p-curves
are made, a curve is within `T / 4` of both surfaces all the way along, not
only where it was sampled: the squared distance of a Bezier piece from an axis
is a polynomial, and its Bernstein coefficients bound it.

That `T / 4` is a distance to each surface, and where the two cross at a flat
angle a point near both can still be far along them from the exact curve. So the
curve is also held to at most `T / 2` from the exact one halfway between its
samples, plus the rounding of the shapes over the sine of the angle between the
axes. Where that takes more knots or samples than are allowed, it is held to
`4 T`, and as a last step only to the surfaces. The result does not say which.

Measured at the default tolerance, on whole cylinders of random radii, angles,
offsets and seams, the largest distance from a point of the exact curve was

- under `T` in all of 830 pairs with the axes 0.01 radians or more apart and
  thinner radii of 0.5 mm to 3 m, radii that nearly agree included;
- `3.3 T` in 168 pairs with thinner radii of 1 to 10 m, over `T` in 3 of them,
  all with radii of 5 or 10 m that are within 1% of each other;
- `46 T` with axes 1e-4 to 1e-2 radians apart: in one set of 100 such pairs
  27 were over `T`, the worst `37 T`, and in another of 40 pairs 11 were, the
  worst `46 T`. There the rounding is most of it, since the cylinders have to be
  long for the curves to be whole. Thin pairs, about 1 mm in radius, can also be
  held only to `4 T`, and have been `2.3 T` off.

Those pairs all have two curves. Of 160 with one and axes 0.1 radians or more
apart, 2 were over `T`, the worst `3.2 T`, both with thinner radii of some metres
and less than 100 `T` from having two. 30 pairs with one curve and axes 1e-4 to
1e-2 radians apart were all under `T`.

These figures are for the default tolerance. Of 60 pairs with radii of 0.5 to
50 mm and tolerances of 1e-8 to 1e-6 mm, 5 were over `T`, one of them by
`176 T`, held only to the surfaces; a second set of 40 had none over `T`.

Moving both cylinders moves the curves with them: to within `0.5 T` in 300 pairs
with axes 0.01 radians or more apart, and in 56 pairs closer to parallel to within
`0.3 T` but for one, which moved by `3.3 T`.

So do not look for the curves of nearly parallel cylinders, of two pipes some
metres wide with nearly one radius, or those made at a tolerance finer than the
default, by their place to within `T`.

Where no such curve or p-curve can be had, the pair is
`IntersectError::ToleranceNotMet`. That happens to wide pairs that barely pass
one through the other, with a thinner radius from about 5 m and the thinner only
a few `T` inside the wider: the p-curves need more samples than are allowed. Of
40 random pairs with thinner radii of 1 to 10 m, 1 to 5 `T` inside, 9 were
refused, none under 6 m; another such set of 80 had 20 refused, from 4.9 m. For
example radii of 9000 and 12000 mm at a right angle, the axes 2999.99998 mm
apart, are refused after about half a minute. It also happens where a rim or
the end of a turn passes a curve at its highest or lowest point and that rounding
over the sine is about `T` or more: 4 of 70 such rims with axes 1e-4 to 3.5e-4
radians apart, and none of 340 with axes 0.1 to 15 degrees apart.

Wide pairs, nearly parallel ones and those with nearly one radius are slow. In a
release build most pairs of a few millimetres take under a second. Half of those
with thinner radii of 1 to 10 m take 7 to 24 s, and the slowest took 71 s. Nearly
parallel ones take 11 s and up to 114 s, and radii of 80 to 400 mm within 5% of
each other 16 s and up to 31 s. Pairs with one curve take less, but where they
almost have two, half of those of 100 mm to 10 m took over 21 s and the slowest
111 s.

Radii that differ by less than `T` are one radius here. Circles of one radius
that are not outside each other are nearest where they cross, and neither side
of the offset between them is the nearer one. So where they cut by less than
`T`, and by more than the distances round by, the result is the lines of the
cut that are inside both patches. If neither is, there is a `Tangent` line on
each side of the offset where that line is inside both and the surfaces are
less than `T` apart. Towards the axis of the larger radius they are the
distance of the axes and the difference of the radii apart, which has to be
less than `T`; on the other side they always are that near. A very shallow cut
of a thin pair is the exception: where both of its lines are less than `T` from
the `Tangent` line on the side away from the axis of the larger radius, that
line is the result, if it is inside both patches.

Where one cylinder of a different radius is inside the other, the lines that a
touching line stands for can be much further from it than for a plane: with
radii `r` and `s`, up to about `sqrt(2 r s T / |r - s|)` to each side, and at
most about the smaller radius. With `T` of 1e-5 mm that is 0.4 mm for radii of
10 and 9.99 mm, and 141 mm for radii of 10000 and 9999.9 mm, each still one
`Tangent` line.

The ellipses of two cylinders are up to about half the sum of the radius
difference and the miss from a surface. Once that sum is about `T`, a rim that
cuts an ellipse can leave its p-curve half of `T`, which is then not enough,
and the pair is `IntersectError::ToleranceNotMet`.

A curve is cut to the part inside both patches, up to rounding, so that a line
can be outside one by up to twice `T` at the most, and any other curve by up
to `T`. A part shorter than `T` is an isolated point. A curve whose ends
are less than `T` apart is closed.

On a fitted curve of two cylinders, a stretch further than `T / 2` outside the
patches is not added to one that is inside them or nearer. Where two rims cut a
curve a little apart, as on two pipes that stand on one plane with a slight
lean, the two are not run together. On its own, within `T`, such a stretch is
still reported, as a short curve or as points.

An arc ends at the edge of the patch itself. A conic that passes an edge by
rounding alone is not cut there, and one that stops that little short of it
touches it in a point. Where a long ellipse runs along the side of its
cylinder, an edge there is met at a very flat angle: hundreds of millimetres of
arc can be within `T` of the edge, and an end of the arc is only as well placed
as the edge is.

## Fitting

`interpolate_curve` gives the curve of a chosen degree through every point, with
optional derivatives at its ends. `interpolate_curve_2d` does the same in a
surface's `(u, v)`.

```rust
use fit::{Parameterization, interpolate_curve};
use geometry::{Point3, Vector3};

let points = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(1.0, 1.0, 0.0),
    Point3::new(2.0, 1.5, 0.0),
    Point3::new(3.0, 1.0, 0.0),
    Point3::new(4.0, 0.0, 0.0),
];
let params = Parameterization::default().parameters(&points)?;
// A cubic that leaves the first point along (1, 1, 0).
let start = [Vector3::new(4.0, 4.0, 0.0)];
let curve = interpolate_curve(3, &params, &points, &start, &[])?;
for (p, &t) in points.iter().zip(&params) {
    assert!((curve.point_at(t)? - *p).length() < 1e-11);
}
# Ok::<(), Box<dyn std::error::Error>>(())
```

Each coordinate is met to `INTERPOLATION_RESIDUAL_MAX`, 1e-12 of the size of the
data in it. If the parameters are too uneven for that, it is
`FitError::NotInterpolated`, not a curve that misses. `interpolation_knots` and
`interpolate_control_points` are the two steps on their own, for rows of any
number of coordinates, such as weighted points.

With degree 3 that curve is smooth, but between points that are very unevenly spaced
it can bulge or turn back. `interpolate_curve_local` also passes through every
point, and between two neighbours it only moves forward, within a quarter of their
distance from the line between them. The price is that its curvature jumps at each
point, and that on smooth, evenly spaced points it is less accurate: with 128 steps
along a sine it is off by up to 5.3e-6, and the smooth curve by 4.6e-8. So use
`interpolate_curve` for points taken evenly from a smooth shape, and the local curve
for uneven ones. `interpolate_curve_local_2d` does the same in a surface's `(u, v)`.

```rust
use fit::{Parameterization, interpolate_curve, interpolate_curve_local};
use geometry::Point3;

// Four points close together on a level line, then two far away, rising to y = 1.
let points = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(0.001, 0.0, 0.0),
    Point3::new(0.002, 0.0, 0.0),
    Point3::new(0.003, 0.0, 0.0),
    Point3::new(0.5, 0.5, 0.0),
    Point3::new(1.0, 1.0, 0.0),
];
let params = Parameterization::default().parameters(&points)?;
let smooth = interpolate_curve(3, &params, &points, &[], &[])?;
let local = interpolate_curve_local(&points)?;

let (mut smooth_top, mut local_top) = (0.0f64, 0.0f64);
for i in 0..=1000 {
    let t = f64::from(i) / 1000.0;
    smooth_top = smooth_top.max(smooth.point_at(t)?.y);
    local_top = local_top.max(local.point_at(t)?.y);
}
assert!(smooth_top > 1.018);
assert!(local_top <= 1.0);
# Ok::<(), Box<dyn std::error::Error>>(())
```

The local curve takes no parameters: point `i` is at the `i`-th of
`Parameterization::CHORD_LENGTH.parameters(&points)`, which keeps it accurate on
uneven points of a smooth shape. It can leave the range of the points by up to a
quarter of a gap, at a sharp corner. Merge points that are closer together than the
model's tolerance first, since the direction from one to the other is noise and the
curve follows it.

`least_squares_curve` gives the curve on your knots that is nearest to your
points, and `least_squares_curve_2d` does the same in a surface's `(u, v)`. Each
end is free, or fixed to a position and any number of derivatives up to the
degree. The curve approximates the points and need not go through them.

```rust
use fit::{EndCondition, Parameterization, least_squares_curve};
use geometry::{Point3, Vector3};
use nurbs::KnotVector;

let points = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(1.0, 1.0, 0.0),
    Point3::new(2.0, 1.5, 0.0),
    Point3::new(3.0, 1.0, 0.0),
    Point3::new(4.0, 0.0, 0.0),
];
let params = Parameterization::default().parameters(&points)?;
let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0])?;

// Start at the first point, leaving along (1, 1, 0), and end at the last point.
let start = EndCondition::Fixed {
    position: points[0],
    derivatives: &[Vector3::new(4.0, 4.0, 0.0)],
};
let end = EndCondition::Fixed {
    position: points[4],
    derivatives: &[],
};
let curve = least_squares_curve(knots, &params, &points, start, end)?;
assert_eq!(curve.point_at(0.0)?, points[0]);
assert_eq!(curve.point_at(1.0)?, points[4]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

A derivative is with respect to the parameter, so its length matters.

`approximate_curve` chooses the knots too. It adds them one at a time, in the
span of the worst point, until the curve is within a `FitTolerance` of every
point. `approximate_curve_2d` does the same in a surface's `(u, v)`.

```rust
use fit::{ApproximationLimits, EndCondition, FitTolerance, approximate_curve};
use geometry::Point3;

// 41 points on half a circle of radius 10, with the angle as the parameter.
let params: Vec<f64> = (0..=40)
    .map(|i| f64::from(i) / 40.0 * std::f64::consts::PI)
    .collect();
let points: Vec<Point3> = params
    .iter()
    .map(|a| Point3::new(10.0 * a.cos(), 10.0 * a.sin(), 0.0))
    .collect();
let limits = ApproximationLimits {
    tolerance: FitTolerance::new(1e-3)?,
    max_interior_knots: 10,
};
let free = EndCondition::Free;
let fit = approximate_curve(3, &params, &points, free, free, limits)?;
assert!(fit.max_residual <= 1e-3);
for (p, &t) in points.iter().zip(&params) {
    assert!((fit.curve.point_at(t)? - *p).length() < 1.001e-3);
}
# Ok::<(), Box<dyn std::error::Error>>(())
```

If the tolerance cannot be met, the error is `FitError::ToleranceNotMet`, with
the reason and the largest distance that was left.

At degree 2 or more, a corner in the points is rounded off between them, and
takes many knots to get close to. To keep the corner itself, fit the points on each
side of it as a curve of its own, with the corner as an `EndCondition::Fixed` of
both, and join the two with `NurbsCurve::join`.

`approximate_curves_shared` fits several curves on one knot vector, each to its
own points, and `approximate_curves_shared_2d` does so in `(u, v)`. All must
start at one parameter and end at one parameter.

```rust
use fit::{ApproximationLimits, EndCondition, FitTolerance, PointSet3, approximate_curves_shared};
use geometry::Point3;

// Two lines with a corner each, at 1/4 and at 3/4.
let params: Vec<f64> = (0..=8).map(|i| f64::from(i) / 8.0).collect();
let [low, high] = [0.25, 0.75].map(|corner| -> Vec<Point3> {
    let point = |&t: &f64| Point3::new(t, (t - corner).abs(), corner);
    params.iter().map(point).collect()
});
let sets = [&low, &high].map(|points| PointSet3 {
    parameters: &params,
    points,
    start: EndCondition::Free,
    end: EndCondition::Free,
});
let limits = ApproximationLimits {
    tolerance: FitTolerance::new(1e-9)?,
    max_interior_knots: 7,
};
let fit = approximate_curves_shared(1, &sets, limits)?;
assert!(fit.max_residual <= 1e-9);
assert_eq!(fit.curves[0].knots(), fit.curves[1].knots());
# Ok::<(), Box<dyn std::error::Error>>(())
```

The tolerance is about the points only. `curve_sag_bound` bounds how far the
curve strays from the straight lines between them, and `curve_sag_bound_2d` does
so in `(u, v)`.

```rust
use fit::curve_sag_bound;
use geometry::Point3;
use nurbs::{KnotVector, NurbsCurve};

// A parabola from (0, 0, 0) to (2, 0, 0) that rises to y = 1.
let points = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(1.0, 1.0, 0.0),
    Point3::new(2.0, 0.0, 0.0),
];
let control = vec![points[0], Point3::new(1.0, 2.0, 0.0), points[2]];
let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
let curve = NurbsCurve::new(knots, control, vec![1.0; 3])?;
// It is at most 0.177 from the two lines. The bound is twice that.
let bound = curve_sag_bound(&curve, &[0.0, 0.5, 1.0], &points)?;
assert!((bound - 0.125_f64.sqrt()).abs() < 1e-15);
# Ok::<(), Box<dyn std::error::Error>>(())
```

`least_squares_control_points` is the same fit for rows of any number of
coordinates. The parts it is made of are public too. This uses them by hand for
a quadratic with both ends free.

- `Parameterization` gives the points their parameters in `[0, 1]`. The default
  is centripetal; `UNIFORM`, `CHORD_LENGTH` and `Parameterization::new(a)`
  for an exponent `a` in `[0, 1]` are the others. A point equal to the one
  before it is an error. `parameters_from_distances(&distances)` does the same
  from the distance between each pair of neighbours, `distances.len() + 1`
  parameters; a distance that is NaN or negative is `InvalidDistance`, and zero
  is `RepeatedPoint`.
- `check_schoenberg_whitney` says whether the parameters can determine a spline
  on the knots, and names a basis function that has no data if not.
- `KnotVector::basis_functions(t)` gives the `degree + 1` basis values at `t`
  and the index of the first control point they belong to.
- `BandedLeastSquares::<K>` takes one row per point, with `K` coordinates on
  the right. Add the rows in order of increasing parameter.
  `solve()` refuses a nearly singular system with
  `FitError::RankDeficient` instead of returning a bad answer.

```rust
use fit::{BandedLeastSquares, Parameterization, check_schoenberg_whitney};
use geometry::Point3;
use nurbs::{KnotVector, NurbsCurve};

let points = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(1.0, 1.0, 0.0),
    Point3::new(2.0, 1.5, 0.0),
    Point3::new(3.0, 1.0, 0.0),
    Point3::new(4.0, 0.0, 0.0),
];
let params = Parameterization::default().parameters(&points)?;
// Four control points, one interior knot.
let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0])?;
check_schoenberg_whitney(&knots, &params)?;

let n = knots.control_point_count();
let mut system = BandedLeastSquares::<3>::new(n, knots.degree() + 1)?;
for (p, &t) in points.iter().zip(&params) {
    let basis = knots.basis_functions(t)?;
    system.add_row(basis.first(), &basis.values, [p.x, p.y, p.z])?;
}
let solution = system.solve()?;
let control = solution
    .coefficients
    .iter()
    .map(|c| Point3::new(c[0], c[1], c[2]))
    .collect();
let curve = NurbsCurve::new(knots, control, vec![1.0; n])?;
// The curve passes within 0.2 of every point.
for (p, &t) in points.iter().zip(&params) {
    assert!((curve.point_at(t)? - *p).length() < 0.2);
}
# Ok::<(), Box<dyn std::error::Error>>(())
```

`FitTolerance` is how far a fit may lie from its data. It is its own type, not
`numeric::Tolerance`, since fitting closely and deciding that two points are
one are different questions.

### A p-curve for an edge

`fit_pcurve` gives an edge's curve `C` a p-curve `p` on a surface `S`, at the same
parameter: `S(p(t))` is near `C(t)` for each `t`. On a plane, a cylinder, a cone, a sphere
and a torus it works out `(u, v)` from the curve's points. A curve may end at a pole of a
sphere or the apex of a cone, but one through either is `GeometryError::AmbiguousNearest`,
since `u` jumps there: split it first. First try `closed_form_pcurve`, which is exact
where there is a closed form (see [Closed-form p-curves](#closed-form-p-curves)). An
ellipse cut obliquely from a cylinder has none:

```rust
use fit::{FitTolerance, PcurveLimits, fit_pcurve};
use geometry::{Cylinder, Ellipse, Frame, ParameterRange, Point3, Vector3, closed_form_pcurve};
use numeric::Tolerance;

// A cylinder of radius 10 cut by a plane at 45 degrees.
let tolerance = Tolerance::default();
let origin = Point3::new(0.0, 0.0, 0.0);
let up = Vector3::new(0.0, 0.0, 1.0);
let upright = Frame::new(origin, up, Vector3::new(1.0, 0.0, 0.0), tolerance)?;
let tilted = Frame::new(
    origin,
    Vector3::new(-1.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 1.0),
    tolerance,
)?;
let turn = ParameterRange::FULL_TURN;
let heights = ParameterRange::new(-20.0, 20.0)?;
let cylinder = Cylinder::new(upright, 10.0, turn, heights, tolerance)?;
let ellipse = Ellipse::new(tilted, 200.0_f64.sqrt(), 10.0, turn, tolerance)?;

assert!(closed_form_pcurve(&ellipse, &cylinder, tolerance).is_none());
let limits = PcurveLimits::new(FitTolerance::new(1e-5)?);
let fit = fit_pcurve(&ellipse, &cylinder, None, limits)?;
assert!(fit.bound <= 1e-5);

// The cylinder's angle is the ellipse's parameter, and the height is a cosine of it.
let p = fit.curve.point_at(2.0)?;
assert!((p.u - 2.0).abs() < 1e-5);
assert!((p.v - 10.0 * 2.0_f64.cos()).abs() < 1e-5);

// The check of an edge against its faces is strict, so an edge stores the next
// number up as its tolerance.
let stored = fit.bound.next_up();
assert!(fit.bound < stored);
# Ok::<(), Box<dyn std::error::Error>>(())
```

About an axis a point gives `u` only up to whole turns, and about the tube of a torus `v`
too. The path goes the right way round however fast the curve is, and it is on the lowest
turn that has none of it before the start of the domain. A curve that passes through the axis
has no angle there, and the error is `GeometryError::AmbiguousNearest`.

On a spline surface the caller gives a function from `t` to `(u, v)`, by what it knows of
the shapes. Without one the error is `FitError::NoParameterMap`. A function can be given on
the other surfaces too: here it is `Some(&|t| Point2::new(t, 10.0 * t.cos()))`.

`fit.bound` is a bound on the distance over the whole domain, not the largest at
the samples, and it is measured against the curve, so a function that is off shows
in it. It is at most the tolerance (`<=`), and at most twice the true error. There
are two exceptions to the second. The bound of a p-curve that is already exact is
8 times what is allowed for rounding, or less. And the bound can be far above the
error where it comes down slowly, as it does along a join of the surface, and at a
corner or a jump in the curve's speed if the tolerance is tight.

`u` and `v` are fitted to one figure. Where that runs out of knots, as on a wide
cylinder, where a radian is far longer than a millimetre, each is fitted as the
length it covers on the surface.

`PcurveLimits::new` allows a cubic with up to 1,000 interior knots, fitted to up to
10,000 samples. `with_degree`, `with_max_interior_knots` and `with_max_samples`
change that. If the bound is still over the tolerance at the last round allowed,
the error is `FitError::PcurveBoundNotMet`, with that bound, or
`FitError::ToleranceNotMet` if the fit itself ran out of knots or samples. An edge that is
itself off the surface is best given a tolerance of more than twice that distance.
Between once and twice, the fit takes more samples, and may be refused.

An edge can run along the edge of its surface's domain, as the rim of a revolved
spline does, or touch it on the way. Rounding, or the error of the fit, would then put
points of the p-curve outside, where the check of a body refuses them. So `fit_pcurve`
moves the control points away from that edge. A p-curve that it returns is inside at
every point that the check takes. If it finds none, it is an error, such as
`FitError::Geometry`.

- The first and the last control point stay as the function gave them. So a function that
  is outside at one of the two ends is an error, even if it is only by rounding.
- A straight p-curve of degree 1 along the edge gets a knot in the middle, since it has no
  other point to move. With `with_max_interior_knots(0)` it cannot have one, and it is an
  error if it rounds outside.
- Where the function itself is outside by more than rounding, nothing is moved. A p-curve
  that is then as far outside at a sample of the fit is an error at once. One that is
  outside at another point of the check is fitted again with more samples, and it is an
  error if they do not mend it.
- A function that is outside only between all those points can still give a p-curve, which
  is then outside there too.

For a function, rounding is taken to go with the size of the domain. One that works out
`(u, v)` from points in space rounds by the size of those, which is more if the face is
small and far from the origin. If the edge is known to be on the edge of the domain, let
the function give exactly that value of `u` or `v`. Without a function this is done
already: a `u` or a `v` that is off an end of the domain by no more than the points round
is taken to be that end. So an edge along the edge of the domain fits, though the face is
far from the origin.

A path that is found to cross the seam of a cylinder leaves the domain of a cylinder that
ends there, and that is an error. Two kinds with both ends inside may be returned:

- If the request is at least as large as the path goes across, a p-curve that stays in the
  domain.
- If the path goes across and back between the points that are looked at, a p-curve that
  goes across there too, by however much the path does.

Nothing is moved by a turn. To get the path as it is, give a cylinder whose `u` starts with
the path instead:

```rust
use fit::{FitError, FitTolerance, PcurveLimits, fit_pcurve};
use geometry::{
    Curve, Cylinder, Ellipse, Frame, ParameterRange, Point2, Point3, Surface, Vector3,
};
use numeric::Tolerance;
use std::f64::consts::TAU;

let tolerance = Tolerance::default();
let origin = Point3::new(0.0, 0.0, 0.0);
let up = Vector3::new(0.0, 0.0, 1.0);
let upright = Frame::new(origin, up, Vector3::new(1.0, 0.0, 0.0), tolerance)?;
let tilted = Frame::new(
    origin,
    Vector3::new(-1.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 1.0),
    tolerance,
)?;
let heights = ParameterRange::new(-20.0, 20.0)?;
let over = |u| Cylinder::new(upright, 10.0, u, heights, tolerance);

// From 5 rad to 8 rad, and the seam is at a whole turn, 6.28.
let arc = ParameterRange::new(5.0, 8.0)?;
let ellipse = Ellipse::new(tilted, 200.0_f64.sqrt(), 10.0, arc, tolerance)?;
let map = |t: f64| Point2::new(t, 10.0 * t.cos());
let limits = PcurveLimits::new(FitTolerance::new(1e-5)?);

let whole = over(ParameterRange::FULL_TURN)?;
let refused = fit_pcurve(&ellipse, &whole, Some(&map), limits);
assert!(matches!(refused, Err(FitError::Geometry(_))));

let fit = fit_pcurve(&ellipse, &over(arc)?, Some(&map), limits)?;
let end = fit.curve.point_at(8.0)?;
assert_eq!(end.u, 8.0);
// A turn back it is on the other cylinder.
let back = whole.evaluate(end.u - TAU, end.v)?;
assert!((back - ellipse.evaluate(8.0)?).length() < 1e-5);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Whoever reads that p-curve on the other cylinder takes `u` modulo a turn. A body does
not: the surface of a face must hold the p-curves of its edges. So there the edge is
split at the seam, or the face is on the cylinder that starts with the path.

### How far a p-curve is from its curve

For a p-curve that is already there, `pcurve_error_bound` gives the same kind of
bound: on the distance in space between `S(p(t))` and `C(t)` at the same `t`, over
the whole domain. The largest distance at the samples says nothing about the points
between them. The parameters it is given are its samples, along with the ends of
the domain and the knots of both curves. More of them bring the bound down towards
the largest error.

The curve may be a line, a circle, an ellipse or a spline, and the surface a
plane, a cylinder, a cone, a sphere, a torus or a spline surface. Any other is
`FitError::UnsupportedCurve` or `FitError::UnsupportedSurface`. Beside a break of the surface the bound comes
down more slowly, so a p-curve that runs along one needs many samples.

```rust
use fit::{
    ApproximationLimits, EndCondition, FitTolerance, approximate_curve_2d, pcurve_error_bound,
};
use geometry::{Cylinder, Ellipse, Frame, ParameterRange, Point2, Point3, Vector3};
use numeric::Tolerance;
use std::f64::consts::PI;

// A cylinder of radius 10 cut by a plane at 45 degrees: half of an ellipse.
let tolerance = Tolerance::default();
let origin = Point3::new(0.0, 0.0, 0.0);
let up = Vector3::new(0.0, 0.0, 1.0);
let upright = Frame::new(origin, up, Vector3::new(1.0, 0.0, 0.0), tolerance)?;
let tilted = Frame::new(
    origin,
    Vector3::new(-1.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 1.0),
    tolerance,
)?;
let (half, heights) = (ParameterRange::new(0.0, PI)?, ParameterRange::new(-20.0, 20.0)?);
let cylinder = Cylinder::new(upright, 10.0, half, heights, tolerance)?;
let ellipse = Ellipse::new(tilted, 200.0_f64.sqrt(), 10.0, half, tolerance)?;

// Its path in (u, v) is (t, 10 cos t), which no spline is exactly.
let samples: Vec<f64> = (0..=64).map(|i| PI * (f64::from(i) / 64.0)).collect();
let path: Vec<Point2> = samples.iter().map(|&t| Point2::new(t, 10.0 * t.cos())).collect();
let [start, end] = [path[0], path[64]].map(|position| EndCondition::Fixed {
    position,
    derivatives: &[],
});
let limits = ApproximationLimits {
    tolerance: FitTolerance::new(1e-4)?,
    max_interior_knots: 60,
};
let pcurve = approximate_curve_2d(3, &samples, &path, start, end, limits)?.curve;

let bound = pcurve_error_bound(&ellipse, &cylinder, &pcurve, &samples)?;
assert!(bound < 2e-4);
# Ok::<(), Box<dyn std::error::Error>>(())
```

The bound includes an allowance for rounding. It is tiny, unless a frame, a
centre or a parameter is far from zero, or the weights of a spline are far apart:
it is about 1e-8 mm at 1e6 mm from the origin, and about 4e-10 mm for a bicubic
patch of 100 mm by 100 mm with weights of 1000 to 1.

### Surfaces from a grid of points

A grid is a flat list of points, with the point at `u` index `k` and `v` index
`l` at `k * v_count + l`, so `v` runs fastest, as in a control net.
`grid_parameters` gives it one list of parameters in each direction. A step from
one line of points to the next counts as its length (to the power of the
`Parameterization`'s exponent), summed over the lines. A side that is one point,
such as a pole, is accepted.

```rust
use fit::{Parameterization, grid_parameters};
use geometry::Point3;

// Three lines of four points: x = 0, 1, 4 along u and y = 0, 1, 2, 4 along v.
let mut points = Vec::new();
for x in [0.0, 1.0, 4.0] {
    for y in [0.0, 1.0, 2.0, 4.0] {
        points.push(Point3::new(x, y, 0.0));
    }
}
let t = grid_parameters(&points, 3, 4, Parameterization::CHORD_LENGTH)?;
assert_eq!(t.u, [0.0, 0.25, 1.0]);
assert_eq!(t.v, [0.0, 0.25, 0.5, 1.0]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

`least_squares_surface` gives the surface on given knots that is nearest to the
points. No boundary is fixed, so its corners are near the grid's, not on them,
unless a side of the grid is one point. An error about the parameters of one
direction names it.

```rust
use fit::least_squares_surface;
use geometry::Point3;
use nurbs::KnotVector;

// Seven by seven points of the saddle z = x y, with x and y as parameters.
let t: Vec<f64> = (0..7).map(|i| f64::from(i) / 6.0).collect();
let mut points = Vec::new();
for &x in &t {
    for &y in &t {
        points.push(Point3::new(x, y, x * y));
    }
}
// Degree 1 both ways holds it exactly. The knot at 1/2 is not needed.
let u_knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0])?;
let v_knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
let surface = least_squares_surface(u_knots, v_knots, &t, &t, &points)?;
assert_eq!(surface.control_points().len(), 6);
let p = surface.point_at(0.3, 0.8)?;
assert!((p - Point3::new(0.3, 0.8, 0.24)).length() < 1e-14);
# Ok::<(), Box<dyn std::error::Error>>(())
```

A side of the grid that is one point, such as the pole of a sphere, stays one
point: every control point of that side is the first of its points. Its points
may differ by rounding, up to `16 * f64::EPSILON` times the largest coordinate of
the grid. There is no normal on such a side. Beside it the normal is near that of
the shape, but not exactly, since the fit doesn't make the surface smooth there.
`approximate_surface`, below, does the same, and can need a few more knots for
it. The functions for rows of numbers, such as
`least_squares_surface_control_points`, don't keep a side.

```rust
use fit::least_squares_surface;
use geometry::{Point3, Surface};
use nurbs::KnotVector;
use std::f64::consts::FRAC_PI_2;

// A quarter turn of a unit hemisphere, seven by seven points. The last line
// along v is the pole, where cos(pi / 2) leaves x and y at about 6e-17.
let t: Vec<f64> = (0..7).map(|i| f64::from(i) / 6.0).collect();
let mut points = Vec::new();
for u in &t {
    for v in &t {
        let (longitude, latitude) = (FRAC_PI_2 * u, FRAC_PI_2 * v);
        let r = latitude.cos();
        points.push(Point3::new(r * longitude.cos(), r * longitude.sin(), latitude.sin()));
    }
}
let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])?;
let surface = least_squares_surface(knots.clone(), knots, &t, &t, &points)?;
let pole = points[6];
assert!(surface.control_points().iter().skip(3).step_by(4).all(|&c| c == pole));
assert!(surface.normal(0.5, 1.0).is_err());
assert!(surface.normal(0.5, 0.999)?.z > 0.999);
# Ok::<(), Box<dyn std::error::Error>>(())
```

`approximate_surface` chooses the knots too. It adds them one at a time, in the
direction where one more knot helps more, until the surface is within a
`FitTolerance` of every point. Each direction has its own limit on knots.

```rust
use fit::{FitTolerance, Parameterization, SurfaceLimits, approximate_surface, grid_parameters};
use geometry::Point3;

// A roof of nine by four points, with its ridge at x = 1/2.
let mut points = Vec::new();
for i in 0..9 {
    for j in 0..4 {
        let x = f64::from(i) / 8.0;
        points.push(Point3::new(x, f64::from(j), 0.5 - (x - 0.5).abs()));
    }
}
let t = grid_parameters(&points, 9, 4, Parameterization::default())?;
let limits = SurfaceLimits {
    tolerance: FitTolerance::new(1e-9)?,
    max_u_interior_knots: 5,
    max_v_interior_knots: 5,
};
let fit = approximate_surface(1, 1, &t.u, &t.v, &points, limits)?;
assert!(fit.max_residual <= 1e-9);
// One knot across the ridge, and none along it.
assert_eq!(fit.surface.u_knots().control_point_count(), 3);
assert_eq!(fit.surface.v_knots().control_point_count(), 2);
# Ok::<(), Box<dyn std::error::Error>>(())
```

The residual is measured at the points only. If the tolerance cannot be met, the
error is `FitError::SurfaceToleranceNotMet`, with the reason, the largest
distance that was left and the knots in each direction.

### When data is hard to fit

Most of these give no error, so check the result where it matters.

| What you see | Why | What to do |
|---|---|---|
| A curve bulges or turns back between two points | The points are very unevenly spaced, or turn sharply. The smooth curve promises only to pass through them | Use `interpolate_curve_local`, which stays within a quarter of the gap |
| A curve kinks or nearly stops where two points are a hair apart | What separates them is noise, and the fit makes it larger | Merge what is closer than the model's tolerance before the fit |
| A surface swings far out between the points with no error, or its fit stops or gives `RankDeficient`, where two grid lines are a hair apart | A difference between the two lines is divided by their gap, and `approximate_surface` checks the points only. It can happen even if the two lines agree | Make one line of the two before the fit. `approximate_surface` at degree 1 in both directions also gets past them, if it may use enough knots |
| A corner is cut | A fit repeats no knot, so it is within the tolerance at the points and not between them. `curve_sag_bound` shows it | Fit each side with the corner as its fixed end, and put them together with `NurbsCurve::join` |
| A pole comes out as a small edge | Its points differ by more than rounding. A side that is one point to rounding is kept | Set the points of that side to one point before the fit |
| `least_squares_surface` is far from its points | It gives the nearest surface for your knots and parameters, however far that is | Use the data's own parameters if you know them, or `approximate_surface`, which holds a tolerance at the points and says where the largest miss is |
| The largest miss grows when `approximate_surface` may use more knots | A knot lowers the sum of the squares, not always the largest miss | Ask again with the error's `achieved` as the tolerance, or allow still more knots |

## Extruding a curve

This gives one surface. For a whole body from a profile, see
[Extruded bodies](#extruded-bodies).

`extrude_line`, `extrude_circle` and `extrude_spline` take the profile, a
`direction` (its own length is ignored), a `length` in millimetres and the
tolerance. Each gives an `Extrusion`: the surface, the `ParameterMap`, and a
`deviation`. The kind of surface follows the profile's type: a line gives a
`Plane`, a circle pushed along its own axis a `Cylinder`, and anything else a
`NurbsSurface` with `S(u, v) = C(u) + v e`, degree 1 in `v`. A spline that is
straight or circular stays a spline.

A line gives a `Plane` whose origin is the line's, whose `x` axis is the
line's direction and whose normal is the line's direction crossed with the
push.

A push that is not perpendicular sweeps a parallelogram, which a plane's
rectangle cannot hold, so the plane's `u` domain is widened to cover it and the
map has a shear. A point of the profile at `t`, pushed `s` along the direction,
is the plane's point at `map.apply(t, s)`, which is `(t + shear * s, scale * s)`.
`scale` is the perpendicular share of the direction, so the plane's `v` is not
the distance pushed unless the push is perpendicular.

A circle whose axis is within the angular tolerance of the direction, either
way, gives a `Cylinder` with the circle's own frame, radius and domain. Its `v`
runs from 0 to `scale * length`, so it is below 0 when the push is against the
axis, and `deviation` is the most a point can be sideways of the true
extrusion because the direction was taken as the axis. Any other direction
gives a spline surface from `NurbsCurve::from_circle`, whose `u` is the
spline's parameter, not the angle (see `AngleMap`), and whose map is
`shear` 0 and `scale` 1.

A direction along or against a line, within the angular tolerance of a
circle's plane, or along a spline's control points seen along the direction,
gives `ConstructError::DirectionInProfilePlane`: the surface would have no
area. A straight spline gets this error only if it is pushed along itself, and
gives a strip otherwise. A bad direction is refused first, then a bad length, then
this. A spline surface is refused for a length over `nurbs::MAX_KNOT`, 2^20 mm.

```rust
use construct::{ExtrudedSurface, extrude_circle, extrude_line};
use geometry::{Circle, Frame, Line, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;

let tolerance = Tolerance::default();
let line = Line::between(Point3::new(0.0, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0), tolerance)?;

// Push up the y axis, 3 mm: a 4 by 3 rectangle in the xy plane.
let up = extrude_line(&line, Vector3::new(0.0, 1.0, 0.0), 3.0, tolerance)?;
assert_eq!(up.map.apply(4.0, 3.0), (4.0, 3.0));

// Push 3 mm along (0.6, 0.8, 0): the same plane, `u` widened to [0, 5.8].
let slanted = extrude_line(&line, Vector3::new(0.6, 0.8, 0.0), 3.0, tolerance)?;
let (u, v) = slanted.map.apply(4.0, 3.0);
let corner = slanted.surface.as_surface().evaluate(u, v)?;
assert!((corner - Point3::new(5.8, 2.4, 0.0)).length() < 1e-12);

// A circle pushed along its own axis is a cylinder, and `v` is the distance.
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    tolerance,
)?;
let circle = Circle::new(frame, 2.0, ParameterRange::new(0.0, 1.5)?, tolerance)?;
let tube = extrude_circle(&circle, Vector3::new(0.0, 0.0, 1.0), 4.0, tolerance)?;
assert!(matches!(tube.surface, ExtrudedSurface::Cylinder(_)));
assert_eq!(tube.map.apply(1.5, 4.0), (1.5, 4.0));

// Tilted, the same circle gives a spline surface.
let tilted = extrude_circle(&circle, Vector3::new(0.0, 0.6, 0.8), 4.0, tolerance)?;
assert!(matches!(tilted.surface, ExtrudedSurface::Spline(_)));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Planar profiles

`Profile::new(outer, holes, crease_angle, tolerance)` takes one outer loop and
any number of holes. Each loop is a `Vec<ProfileCurve>`, a ring in order: a
`Line`, a `Circle` (or an arc of one) or a `NurbsCurve`, each ending where the
next starts and the last at the first. A curve is a `Line` or a `Circle` because
the caller made it one: a straight or circular spline stays a spline.

What it does, in order:

- The crease angle must satisfy `0 < angle <= pi`; use `tolerance.angular()`
  unless the data's joins are rounded more than that (see
  [Creases](#creases)).
- No loop is empty. Zero holes is fine.
- Each curve's end must be strictly under the linear tolerance from the start of
  the next (`Point3::coincides_with`). A one-curve loop compares its own end with
  its start. Nothing is snapped and smooth neighbours are not merged.
- Each spline is cut at its creases. A piece is an edge of its own, and
  `ProfileLoop::sources()` gives, for each edge, the index of the caller's curve
  it came from.
- The plane comes from the outer loop alone: the normal is Newell's vector of
  the control polygon, with the sign chosen so that its component of largest
  magnitude is positive (so a profile in the xy plane always has +z, whichever
  way it runs), and the origin is the mean of the polygon's vertices. The frame's
  x axis follows the world axis the normal is least along. A loop whose polygon
  is collinear or goes out and back has no plane: `ConstructError::NoPlane`.
- Every control point of every loop must be strictly less than
  `PLANARITY_FRACTION * tolerance.linear()` from the plane, a tenth of the linear
  tolerance. A distance equal to it is refused with `ConstructError::NotPlanar`,
  which names the loop, the caller's curve and the distance. Control points bound
  a curve, so every point of it is under the limit. A tilted arc can be refused
  though its own points are within the limit, by up to `sqrt(2)`; a spline's
  control points can be further out than the spline.
- Each edge gets its p-curve on the plane, with the same parameter: a `Line2`, a
  `Circle2` (counterclockwise when the circle's axis points along the plane's
  normal, clockwise when against it) or, for a spline, a `NurbsCurve2` with the
  control points in the plane's axes and the knots and weights unchanged.
- The area each loop encloses is found from its p-curves, in the frame's axes:
  `ProfileLoop::area()` is signed, positive counterclockwise seen from the
  normal. A line's and a circle's are closed forms, a spline's is Gauss-Legendre
  over each knot span (at least 16 points), exact for a polynomial spline and
  close to rounding for a smooth rational one. A loop whose area, ignoring sign,
  is under its perimeter times the linear tolerance has no reliable sign:
  `ConstructError::AreaTooSmall`. A loop whose area equals it is accepted.
- The outer loop must have a positive area and each hole a negative one. A loop
  the wrong way is reversed and `ProfileLoop::reversed()` says so: edges and
  sources in the opposite order, each curve run the other way, the p-curves made
  again. A line keeps its origin and has its direction negated, a circle takes the
  frame `(centre, -z, x)`, and both take the negated domain, so the point at `-t`
  is the original's at `t`. A full-turn circle on `[s, e]` whose negated span is
  a rounding longer than `Circle::new` accepts ends at `-e + TAU` instead, a
  rounding short of `-s`: there `-s` is outside the domain, and the end point is
  the original's at `s` within the linear tolerance. A spline is reversed by
  `NurbsCurve::reversed`, on its own domain. `Profile::area()` is the outer loop's area plus the holes'
  (which are negative): the net area.

The errors are reported stage by stage over all loops (the outer loop, then the
holes in order, lowest curve first): `InvalidCreaseAngle`, `EmptyLoop`, `Gap`,
`Crease`, `NoPlane`, `NotPlanar`, `AreaTooSmall`, then what reversing a spline
refuses. Whether a loop crosses itself, and whether a hole lies inside the outer
loop, is not checked.

```rust
use construct::{Profile, ProfileCurve};
use geometry::{Line, Point3};
use numeric::Tolerance;

let tolerance = Tolerance::default();
let corners = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)];
let outer: Vec<ProfileCurve> = (0..4)
    .map(|i| {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let line = Line::between(
            Point3::new(a.0, a.1, 0.0),
            Point3::new(b.0, b.1, 0.0),
            tolerance,
        )?;
        Ok(ProfileCurve::Line(line))
    })
    .collect::<Result<_, geometry::GeometryError>>()?;
let profile = Profile::new(outer, vec![], tolerance.angular(), tolerance)?;
assert_eq!(profile.outer().edges().len(), 4);
assert_eq!(profile.outer().sources(), &[0, 1, 2, 3]);
assert_eq!(profile.area(), 12.0);
assert!(!profile.outer().reversed());
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Revolving a curve

This gives one surface. For a whole body from a profile, see
[Revolved bodies](#revolved-bodies).

`revolve_line`, `revolve_circle` and `revolve_spline` take the profile, a point
on the axis, the axis's direction (its own length is ignored), an `angle` in
radians and the tolerance. Each gives a `Revolution`: the surface, a
`RevolutionMap`, the `collapsed` sides and a `deviation`. The profile must be in
a plane that holds the axis and on one side of it. The turn is counter-clockwise
about the direction, from the profile (angle 0) to `angle`, which is positive
and at most a full turn, `std::f64::consts::TAU` (a full turn is accepted). A
clockwise turn is a turn about the reversed direction.

A line whose angle to the axis is within the angular tolerance of 0 or pi
(`<`) gives a `Cylinder`, where `u` is the angle and `v` runs along the axis
from the foot of the line's start on the axis. A line within the angular tolerance of a
right angle (`<`) gives a `Plane`, whose domain holds the swept sector widened by the
linear tolerance, as import widens one, and whose map is polar: the `(u, v)` of a
point are its coordinates in the plane's axes. Any other line gives a `Cone` through
its two ends. Its `z` is the axis, or the axis reversed where the line gets farther
from the axis that way, since a `Cone` widens along its `z`. `u` is the angle, or its
negative when `z` is reversed, and `v` runs along that `z` from the foot of the line's
start. A line whose ends are out of the profile's plane by different amounts is skew
to the axis: what it goes sideways widens nothing, so unless it is within the
tolerance of along or square to the axis by its direction, its angle is the one in
that plane, which can make it a `Cylinder` too. An end that would be a cone's apex
(below) counts as on the axis for that angle.

An arc whose centre is less than the linear tolerance from the axis (`<`) gives a
`Sphere`, and any other a `Torus`, whose ring radius is the centre's distance. Both have
the axis for their `z` and the angle for `u`, and `v` is the angle round the arc, up
from the side away from the axis. Out of the profile's plane by less than the tolerance,
the arc is judged in that plane. The tube of a torus may be as wide as its ring or wider
if the arc stays on the outer part. An arc that gets to the linear tolerance from the axis
or nearer, with its centre off the axis, is `Geometry(TorusReachesAxis)`, and so is one
with its centre the tolerance or more past the axis, which is all on the inner part. That
includes a gently bulged side, as of a barrel, however far it is from the axis. The arc's
spline, from `NurbsCurve::from_circle`, can be turned instead if its control points stay
on the profile's side, as a barrel's do. A sphere whose centre was a little off the axis
still goes through the ends of the arc, so its radius can differ from the arc's, for a
short arc near a pole by far more than the centre was off.

A spline gives a `NurbsSurface` of degree 2 in `u`, where `u` goes round the axis and `v`
along the profile, and `u` is the parameter of the spline `NurbsCurve::from_circle` makes
of a circle over `[0, angle]`, not the angle (see `AngleMap`), and `v` is the profile's
own parameter. The row of the net at `u = 0` is the profile's control points, bit for
bit. A full turn closes to rounding.

`RevolutionMap::apply(t, angle)` gives the surface's `(u, v)` for the profile's
point at `t`, turned by `angle`. It fails with `Geometry(ParameterOutOfDomain)`
for an angle outside `[0, turn]` (both ends are inside), and for a circle, whose
`t` is its angle, for a `t` off the arc. For a line or a spline `t` is not
checked: the surface refuses a `v` outside its domain when it is evaluated.
`collapsed` says which ends of the profile, less than the linear tolerance from the axis,
make a side of the surface a single point: a cone's apex, or the poles of a sphere. A
cone also has its apex at an end that is past the axis in the profile's plane, though out
of that plane by enough to be further from it, and so has a sphere its pole. A cylinder,
a plane and a torus have none. A spline surface is not moved onto the axis, but a cone's
apex and a sphere's pole are on it exactly. For a line within the angular tolerance of
parallel or perpendicular, for an end of a cone's line that is put on the axis or is out
of the profile's plane, and for an arc that is out of that plane or has its centre or an
end put on the axis, `deviation` is the most a point can be off the true revolution.

The checks run in this order. The axis direction must not be zero or non-finite
(`Geometry(InvalidDirection)`) and the origin must be finite
(`Geometry(NonFinitePoint)`). An `angle` that is NaN, infinite, zero or negative
is `ConstructError::InvalidAngle`, and one over `TAU` is
`Geometry(ExceedsFullTurn)`. A profile with every control point less than the
linear tolerance from the axis is `ProfileOnAxis`. One with a control point at
least the linear tolerance out of the plane through the axis and its farthest
control point is `ProfileNotInAxisPlane`. One whose signed distance from the
axis reaches minus the linear tolerance (`<=` crosses) is `ProfileCrossesAxis`.
A farthest sweep under the linear tolerance is `Geometry(ExtentBelowTolerance)`.
A line is tested at its ends, which is exact. A circle is tested on the arc,
against the side of its point farthest from the axis; its control polygon is not
used, as its corners reach further than the arc. A spline is tested by its
control points, so a curve whose control polygon reaches past the axis is
refused.

```rust
use construct::{RevolvedSurface, revolve_circle, revolve_line};
use geometry::{Circle, Frame, Line, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;
use std::f64::consts::{FRAC_PI_2, PI};

let tolerance = Tolerance::default();
let origin = Point3::new(0.0, 0.0, 0.0);
let z = Vector3::new(0.0, 0.0, 1.0);

// A line parallel to the z axis, 2 mm out, turned a quarter: a cylinder.
let wall = Line::between(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 5.0), tolerance)?;
let tube = revolve_line(&wall, origin, z, FRAC_PI_2, tolerance)?;
assert!(matches!(tube.surface, RevolvedSurface::Cylinder(_)));
let (u, v) = tube.map.apply(2.5, FRAC_PI_2)?;
let point = tube.surface.as_surface().evaluate(u, v)?;
assert!((point - Point3::new(0.0, 2.0, 2.5)).length() < 1e-12);

// A slanted line from the axis is a cone, and its apex side is collapsed.
let slant = Line::between(origin, Point3::new(3.0, 0.0, 4.0), tolerance)?;
let cone = revolve_line(&slant, origin, z, PI, tolerance)?;
assert!(matches!(cone.surface, RevolvedSurface::Cone(_)));
assert!(cone.collapsed.v_start && !cone.collapsed.v_end);

// A half circle about a centre on the axis is a sphere, collapsed at both
// poles. Its radius is 2 at every point of the surface.
let frame = Frame::new(origin, Vector3::new(0.0, 1.0, 0.0), z, tolerance)?;
let arc = Circle::new(frame, 2.0, ParameterRange::new(0.0, PI)?, tolerance)?;
let sphere = revolve_circle(&arc, origin, z, PI, tolerance)?;
assert!(matches!(sphere.surface, RevolvedSurface::Sphere(_)));
assert!(sphere.collapsed.v_start && sphere.collapsed.v_end);
let (u, v) = sphere.map.apply(FRAC_PI_2, FRAC_PI_2)?;
let point = sphere.surface.as_surface().evaluate(u, v)?;
assert!((point - Point3::new(0.0, 2.0, 0.0)).length() < 1e-12);

// About an axis 5 away from the centre a whole circle is a torus.
let ring = Circle::new(frame, 2.0, ParameterRange::FULL_TURN, tolerance)?;
let torus = revolve_circle(&ring, Point3::new(5.0, 0.0, 0.0), z, PI, tolerance)?;
let RevolvedSurface::Torus(torus) = torus.surface else {
    panic!("an arc off the axis gives a torus");
};
assert_eq!([torus.major_radius(), torus.minor_radius()], [5.0, 2.0]);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Frames along a path

`PathFrames::new(path, rule, tolerance)` gives the frame a sweep places its
profile in at each parameter of a smooth path, by one of three `FrameRule`s:
`RotationMinimising { start }` (the default: the frame turns as little as it
can, by the double reflection of Wang, Juttler, Zheng and Liu, 2008),
`FixedDirection(d)` (as an extrusion does) and `Frenet`. A frame is a `Frame`
at `path.evaluate(u)` with `z` the unit tangent, `x` the rule's normal and `y`
their cross product; at a break the tangent is `Curve::tangent`'s (`After`, but
`Before` at the end of the domain). `frame_at(u)` gives it.

The rotation-minimising frames are carried from the start by steps between
samples that depend on the path and the tolerance only: each smooth piece starts
as 4 equal steps (`INITIAL_STEPS_PER_PIECE`), and a step is halved while one
step differs by more than `STEP_ERROR` (1e-12 rad) from two steps through its
midpoint, or from two through a point 0.382 of the way along it (a difference of
exactly `STEP_ERROR` is accepted). The second point keeps a step that holds
whole turns of a helix from reading as no twist. A step whose ends do not fix the
turn between them, because its chord is at most the linear tolerance or all but
square to the two tangents, is halved too, unless its end and both those points
are within that tolerance of its start.

A frame at a parameter between two samples is one step from the sample before it.
Where the ends of that step do not fix the turn well, as just past a sample, it
comes by whichever fixes it best: that step, one from the sample after, or two from
the sample before through a point between. So a frame never depends on which other
parameters were asked, or in what order, and a second `PathFrames` on the same
input gives the same frames bit for bit. `samples()` lists the parameters. More
than `MAX_STEPS` (2^18) steps is `FrameError::TooManySteps`.

What a path does inside the linear tolerance is not followed. After a cusp, or a
bend tighter than the tolerance, every later frame of a path that is not plane is
off, by any angle where the bend is all but a cusp. On a plane path these frames
are right but for rounding, up to 1.2e-3 rad measured 1 km from the origin, with
two exceptions. Where the tangent is reversed from one sample to the next, `x`
stays instead of turning half round in the plane, or ends on either side if rounding
decides. And a corner between knots a few ulps apart can turn every later frame by
up to 0.01 rad for each step that goes round it.

Failures are `FrameError`s. `new` checks, in order: the rule's vector (zero or
not finite is `Geometry(InvalidDirection)`), then creases of the path at the
angular tolerance (`Crease`: an angle of `tol.angular()` or more, a reversal
included; the lowest break decides), then, for the rotation-minimising rule,
that `start` is not along the start tangent, within `tol.angular()` of parallel
or antiparallel (`<`; `DirectionAlongTangent`). Fixed direction and Frenet are checked only where
asked: `frame_at` gives `DirectionAlongTangent` or `NoCurvature` at that
parameter, and `Geometry(ParameterOutOfDomain)` for a parameter off the path.
The Frenet frame is refused where the size of the part of the second derivative
square to the tangent, times the domain's length squared over two, is at most
the linear tolerance. `frenet_frame`, `fixed_direction_frame` and `double_reflection`
(one step) are also public. A single step can turn `x` by any angle where its
chord is only rounding or is square to the two tangents; `PathFrames` goes round
such steps.

```rust
use construct::{FrameRule, PathFrames};
use geometry::{Circle, Curve, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;

let tolerance = Tolerance::default();
let plane = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    tolerance,
)?;
let arc = Circle::new(plane, 2.0, ParameterRange::new(0.0, 3.0)?, tolerance)?;

// Start with x along the plane's normal. On a plane path the frame turns with
// the tangent and no more, so x stays along it.
let rule = FrameRule::RotationMinimising { start: Vector3::new(0.0, 0.0, 1.0) };
let frames = PathFrames::new(&arc, rule, tolerance)?;
let end = frames.frame_at(3.0)?;
assert!((end.origin() - arc.evaluate(3.0)?).length() == 0.0);
assert!((end.x_axis() - Vector3::new(0.0, 0.0, 1.0)).length() < 1e-9);
assert_eq!(frames.samples().first(), Some(&0.0));

// Frenet on a circle: x is the principal normal, towards the centre.
let frenet = PathFrames::new(&arc, FrameRule::Frenet, tolerance)?;
let at_start = frenet.frame_at(0.0)?;
assert!((at_start.x_axis() - Vector3::new(-1.0, 0.0, 0.0)).length() < 1e-9);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Swept surfaces

`sweep(profile, path, rule, limits, tolerance)` carries a profile along a path
and returns a `Sweep`: a one-piece `Loft` through the profile placed at a row of
path parameters, with the error it was measured to have. `profile` is the
segments of one section, given in place at the start of the path: its points keep
the coordinates they have in the start frame, in the frame at every other
parameter (`FrameRule` as in the previous section). Knots and weights are
unchanged by the placement.

`SweepLimits::new(tolerance)` takes a `FitTolerance`, which has no default and so
neither has the limits; `with_max_added_sections(n)` caps the sections added to
the first layout (default: no cap). The layout is the path's domain cut at its
breaks, each piece in 4 equal steps (`INITIAL_STEPS_PER_PIECE`). The first section
is the profile bit for bit and the last is its placement at the end of the path.
The loft's `v` for a section is its path parameter over the domain, so
`section_parameters` says where each section is.

The error is measured at three samples in each span between sections (at 0.25,
0.5 and 0.75 of it): the largest distance between a column of the loft's control
net and the placed control point. At a sample, every point of the placed profile
is within it of the surface point at the same `(u, v)`. **Between samples it is
not proved**, and the frames' own error is not part of it. Three samples can all
miss a path that repeats between them, such as a helix of many turns, so before a
sweep is accepted every span is looked at once more, at `(3 - sqrt 5) / 2` of it,
and a span where the loft is more than twice the tolerance off there is split.
The worst span is split
at its midpoint until `max_sampled_error <= tolerance` (equal passes). Only that
is `Ok`: a spent budget is `SweepToleranceNotMet { reason: Budget, .. }` and a
loop that cannot improve (the error not halving, a midpoint that is not between
its ends, or a section closer than the linear tolerance to a neighbour) is
`reason: Stalled`; both say `achieved`, `tolerance` and `sections`.

While the worst span is too coarse for its error to say much, the sweep goes on
splitting instead of stalling. A span is too coarse when the path or its frame
turns more than 60 degrees over it, when the path bends toward directions more
than 60 degrees apart at two samples (a steep spiral goes round while its tangent
barely turns), or when the samples met the tolerance and the check between them
did not. So a spiral given as one curve is swept. A path of very uneven speed,
such as a rational curve with weights some tens to one, can still stall, whether
or not it turns; give it more knots. A tolerance of at most 256 epsilons of the
largest coordinate is under the rounding, and is not waited for.

The sections grow with the turning and each pass fits them all again, so the time
grows with the square of the turning. A tolerance that cannot be met, such as one
under the noise of a path, is refused once the error stops falling, which can
take as many sections as a sweep to that level.
`with_max_added_sections` bounds both.

`sweep_loops(loops, path, rule, limits, tolerance)` sweeps the loops of one
profile at one row of sections and returns a `Sweep` for each. At every `v` the
surfaces then hold one affine copy of the profile's plane, so a hole stays
inside the outer loop however thin the wall is.

A path that bends more tightly than the profile's extent on its inner side would
make the surface fold. At each section placed, and at the three samples of every
span, the ratio of that extent to the path's radius of curvature is checked, and a
ratio of 1 or more is `ConstructError::SweepFolds { parameter, extent_ratio }`,
reported before the tolerance is judged. A profile wholly outside a bend, and a
straight path, never fold. The extent is found by sampling, so a fold between
samples can be missed.

Errors, in order: no segments; the frames (`ConstructError::Frame`, the path's
creases and start first, then each section's frame, with `SweepFolds` checked
at each section once its frame is found); the loft's own errors; at each sample,
the frame, which is where a Frenet sweep meets an inflection between sections,
then `SweepFolds`; then the stops.

```rust
use construct::{FrameRule, SweepLimits, sweep};
use fit::FitTolerance;
use geometry::{Circle, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};

let tolerance = Tolerance::default();
let plane = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    tolerance,
)?;
let arc = Circle::new(plane, 2.0, ParameterRange::new(0.0, 1.5)?, tolerance)?;
// A segment from the path's start toward its centre.
let profile = NurbsCurve::new(
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
    vec![Point3::new(2.0, 0.0, 0.0), Point3::new(1.5, 0.0, 0.0)],
    vec![1.0, 1.0],
)?;
let rule = FrameRule::RotationMinimising { start: Vector3::new(-1.0, 0.0, 0.0) };
let limits = SweepLimits::new(FitTolerance::new(1e-4)?).with_max_added_sections(100);

let swept = sweep(&[profile], &arc, rule, limits, tolerance)?;
assert!(swept.max_sampled_error <= 1e-4);
assert_eq!(swept.section_parameters[0], 0.0);
assert_eq!(*swept.section_parameters.last().unwrap(), 1.5);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Compatible curves and ruled surfaces

`make_compatible(&curves, tolerance)` gives the curves what a surface through
them needs in common, and returns new curves in input order, as
`CompatibleCurve`s. Nothing stored is changed, and no p-curve is written; a
caller that has p-curves follows each curve's `map`. Each result has:

- the first curve's domain, as `ruled_surface`'s `u`; the first curve's map is the
  identity, and `DomainMap::apply(u)` gives `c + (u - a) * ((d - c) / (b - a))`
  from a curve's domain `[a, b]` onto `[c, d]`, with the ends mapped to the ends
  exactly;
- the highest degree of the input, each lower curve raised with
  `elevate_degree`; `bound` is the sum of the bounds of those elevations, 0.0
  if there were none;
- one knot vector: every interior knot of any curve, at the largest
  multiplicity any curve has there, so knots are inserted where a curve lacked
  them (the shape is kept, to within rounding and `bound`);
- first and last weights of exactly 1.

Knots count as one if they are closer than `KNOT_MERGE_FRACTION * (d - c)`, with
`KNOT_MERGE_FRACTION` 2^-44 (about 5.7e-14) and `[c, d]` the common domain; at that
distance they stay two (`<`). A group is measured from its lowest knot, not from
neighbour to neighbour, so grouping is not transitive, and it takes the value of
that lowest knot. `knot_shift` is the largest distance a knot of the curve was
moved, in the common parameter. Moving a knot changes the curve by about its
derivative times that, and neither `bound` nor `knot_shift` bounds it. Measured for
degrees 1 to 8 on two control polygons with knots a quarter of the domain apart,
the change stayed under a tenth of the default linear tolerance at a model size of
2^20 mm. It is larger where the curve's own knots are closer together. Merged
knots must still fit the degree, and no knot may be that close to an end of the
domain.

It checks, in this order, and within a check the lowest index first:

1. `NoCurves`, for an empty slice;
2. `UnequalEndWeights`, if a curve's first and last weights differ (compared
   exactly, so that neighbouring faces can share a boundary bit for bit);
3. `MixedClosure`, if one curve is open and another closed (closed: the first
   and last control points are strictly closer than the linear tolerance);
4. `Nurbs(WeightsTooFarApart)`, if dividing a curve's weights by its first
   leaves one non-finite or below `f64::MIN_POSITIVE`;
5. the errors of `elevate_degree`;
6. `KnotAtEnd`, for an interior knot that, mapped, is closer than the limit to
   an end of the domain;
7. `Nurbs(InteriorMultiplicityTooHigh)`, when merged knots of one curve would
   be repeated more than the degree;
8. the errors of `insert_knot`.

`ruled_surface(&first, &second, tolerance)` makes the two compatible, and gives a
`RuledSurface`: a `NurbsSurface` with the curves' knots in `u` and degree 1 in
`v` over `[0, 1]`, `v = 0` the first curve and `v = 1` the second, and the two
`CompatibleCurve`s. The net row `[2i]` is the first curve's control point `i`
and `[2i + 1]` the second's, copied bit for bit. It is always a spline: two
coplanar lines give a flat strip that is not a `Plane`, and two circles a
cylinder or cone that is not a `Cylinder` or `Cone`, so compare such a
surface as a point set. Every ruling `v -> S(u, v)` is straight, and `v` is the
fraction along it unless the weights of the two curves differ at `u`. Two
curves that coincide are not refused: the surface has no area. It fails as
`make_compatible` does.

```rust
use construct::{make_compatible, ruled_surface};
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsError};

fn line(p: Point3, q: Point3, start: f64, end: f64) -> Result<NurbsCurve, NurbsError> {
    NurbsCurve::new(
        KnotVector::new(1, vec![start, start, end, end])?,
        vec![p, q],
        vec![1.0, 1.0],
    )
}

let tolerance = Tolerance::default();
let a = line(Point3::new(0.0, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0), 1.0, 3.0)?;
let b = line(Point3::new(0.0, 3.0, 1.0), Point3::new(4.0, 1.0, 2.0), 10.0, 18.0)?;

// Both end up on [1, 3]: the second's parameter 14 is the middle, so 2.
let pair = make_compatible(&[a.clone(), b.clone()], tolerance)?;
assert_eq!(pair[1].curve.domain(), a.domain());
assert_eq!(pair[1].map.apply(14.0), 2.0);

// The ruled surface between two skew lines: at u = 2 (halfway along both) and
// v = 0.5, the middle of the segment from (2, 0, 0) to (2, 2, 1.5).
let surface = ruled_surface(&a, &b, tolerance)?;
let point = surface.surface.point_at(2.0, 0.5)?;
assert!((point - Point3::new(2.0, 1.0, 0.75)).length() < 1e-12);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Lining up sections

Before a surface is built through several sections, they must pair up: the same
number of segments, the same way round, and, for closed ones, starting at
matching places. `line_up_sections(&sections, options, tolerance)` takes the
sections, each a `Vec<NurbsCurve>` of segments one after the next, and returns
`LinedUp` (fields `sections`, `changes`; marked `#[non_exhaustive]`, so read only). Section 0 is the reference and is never changed.
Each later section is lined up with the one before it *as already lined up*, so
a loft can bend by more than a right angle in all. The input is not changed;
`changes[i]` is a `SectionChange` (fields `turned`, `start`) that says what was done to
section `i`.

Words used here. A section's *joint* `j` is the first control point of segment
`j`, as stored. An open section of `n` segments has `n + 1` joints (the last is
the last control point of the last segment), a closed one has `n`. A section is
closed when the end of its last segment is strictly closer than the linear
tolerance to the start of its first. *Turned* means the segments in the other
order, each reversed with `reversed()`, once per call.

- **Open sections** are turned if that brings their joints nearer to the
  previous section's. The *twist* is the sum of the squared distances between
  corresponding joints, and it is compared exactly, as the greatest
  `sum a_j . b_j`, with `numeric::compare_dot_sums`. A tie keeps the section as
  given. The start of an open section is never moved.
- **Closed sections of two or more segments** are turned if their vector area
  (half the integral of `p x dp`, by Gauss-Legendre) points away from the
  previous section's: an angle of more than a right angle. Then the list of
  segments is rotated to the shift with the least twist. `StartMove::Segment(k)`
  says that new segment `j` is segment `(j + k) % n` of the section as turned;
  the segments themselves are not touched. A tie takes the smallest shift, so a
  section that already starts at one of two equally good places is kept, and the
  answer is the same every time.
- **A closed section of one segment** has no joint to choose, so it starts at
  the point of the curve nearest to the previous section's start after the two
  sections' arc-length centres are moved together (so that a circle moved
  sideways is not started half a turn away). If a knot is closer to that point
  than an eighth of the linear tolerance, it starts at the knot.
  `StartMove::Parameter(t)` says it was moved with `with_start` to parameter `t`
  of the section as turned. A start within the linear tolerance of that point is
  kept, and so is a start where the closing joint is a crease: the section stays
  as it is. It is a crease if its angle is the angular tolerance or more (`>=`)
  and also more than rounding can cause, which is 64 roundings of the largest
  coordinate over the shorter control leg at the joint, legs under a hundredth of
  the linear tolerance (`<`) not counted. An angle equal to that is a crease.
  Two different points that are equally near, to within the linear tolerance, are
  refused as `AmbiguousStart`, not broken by rounding.
- `LineUpOptions::default().with_as_given(true)` skips all of that: the checks below still
  run, and the sections come back as they are.

Checked, in this order: for each section in index order, `EmptySection`,
`SectionGap` (the end of a segment is not strictly closer than the linear
tolerance to the start of the next; a section may be open, so the last segment
is not compared with the first) and `SegmentCount` (against section 0's);
then `MixedSectionClosure`, which names the lowest open and the lowest closed
section. Then, for closed sections, in index order: `NoOrientation` (the length
of the vector area is under the perimeter times the linear tolerance, equal is
accepted), `OrientationsAtRightAngles` (the angle between two vector areas is
less than the angular tolerance from a right angle, equal is accepted; give
`as_given` to go on) and `AmbiguousStart`. The first error wins, and an error of
the first group in any section comes before all of the second. Errors of
`reversed` and `with_start` come back as `Nurbs(_)`, and of evaluation as
`Geometry(_)`.

Line sections up before `make_compatible`: moving a start moves the knots.

```rust
use construct::{LineUpOptions, StartMove, line_up_sections};
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsError};

fn line(p: [f64; 3], q: [f64; 3]) -> Result<NurbsCurve, NurbsError> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
        vec![Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2])],
        vec![1.0, 1.0],
    )
}

let tolerance = Tolerance::default();
let corners = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
// A square at height `z` whose first segment starts at corner `first`.
let square = |z: f64, first: usize| -> Result<Vec<NurbsCurve>, NurbsError> {
    (0..4)
        .map(|i| {
            let (p, q) = (corners[(first + i) % 4], corners[(first + i + 1) % 4]);
            line([p[0], p[1], z], [q[0], q[1], z])
        })
        .collect()
};

// The second square starts at the opposite corner.
let sections = [square(0.0, 0)?, square(1.0, 2)?];
let lined = line_up_sections(&sections, LineUpOptions::default(), tolerance)?;
assert!(!lined.changes[1].turned);
assert_eq!(lined.changes[1].start, StartMove::Segment(2));
assert_eq!(lined.sections[1][0].control_points()[0], Point3::new(1.0, 1.0, 1.0));

// Used as given, nothing moves.
let same = line_up_sections(&sections, LineUpOptions::default().with_as_given(true), tolerance)?;
assert_eq!(same.sections, sections);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Splitting sections at matching points

Sections that should be lofted together may have different numbers of segments:
a square has four, a rounded rectangle eight. `split_sections_at(&sections,
&points, tolerance)` cuts each section where the caller says, so that all end up
with the same number of pieces. `points` has one `MatchPoints` per section, in
order, and every list has as many points as the first. A `MatchPoint::new(segment,
parameter)` is a place on a section: the segment's index and a parameter in that
segment's own domain, ends included. It is a parameter, not a position in space,
so no search is needed. The end of segment `k` and the start of segment `k + 1`
are the same place. Within a list the points run along the section, each strictly
after the one before. `MatchPoint` and `MatchPoints` are `#[non_exhaustive]`
(`MatchPoints` wraps a list: `new`, `push`, `as_slice`, `len`, `into_vec`; `default()` is empty). The proposing helper
of a later task returns the same `MatchPoints`.

- A point at an existing joint adds no piece.
- A joint that is not listed is joined up if it is smooth: the angle between the
  tangents on its two sides is strictly under the angular tolerance. The two
  curves become one, raised to the higher degree, and the second part's
  parameter goes on from the end of the first (`NurbsCurve::join`). At or over
  the tolerance it is a crease, and the error `UnlistedCrease { section, joint,
  angle }` names it by the index of the segment that starts there (0 is also the
  seam of a closed section).
- An open section with `n` points comes back as `n + 1` pieces, one fewer for a
  point at its very start and one for its very end. A closed section comes back
  as `n` pieces, the first starting at the first point. Line the results up with
  `line_up_sections` afterwards if the starts must match.
- A piece whose length is less than or equal to the linear tolerance is
  `PieceTooShort`. The length is the sum of the straight distances between the
  ends of its parts, one part for each segment it covers.
- The other errors are `MatchPointListCount`, `NoMatchPoints`, `MatchPointCount`,
  `MatchPointOutOfRange` and `MatchPointsNotAscending`; see the function's docs
  for the order they are checked in.

A rounded rectangle cut at the middles of its four arcs has the four pieces of a
square, here lofted to one:

```rust
use construct::{LoftOptions, MatchPoint, MatchPoints, loft, split_sections_at};
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsError};

fn line(p: [f64; 2], q: [f64; 2], z: f64) -> Result<NurbsCurve, NurbsError> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
        vec![Point3::new(p[0], p[1], z), Point3::new(q[0], q[1], z)],
        vec![1.0, 1.0],
    )
}

// A quarter circle from `p` to `q` with its corner at `c`.
fn arc(p: [f64; 2], c: [f64; 2], q: [f64; 2], z: f64) -> Result<NurbsCurve, NurbsError> {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?,
        vec![Point3::new(p[0], p[1], z), Point3::new(c[0], c[1], z), Point3::new(q[0], q[1], z)],
        vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
    )
}

let tolerance = Tolerance::default();
// Half sides 2 and 1, corner radius 0.5: line, arc, line, arc, ...
let rounded = vec![
    line([-1.5, -1.0], [1.5, -1.0], 0.0)?,
    arc([1.5, -1.0], [2.0, -1.0], [2.0, -0.5], 0.0)?,
    line([2.0, -0.5], [2.0, 0.5], 0.0)?,
    arc([2.0, 0.5], [2.0, 1.0], [1.5, 1.0], 0.0)?,
    line([1.5, 1.0], [-1.5, 1.0], 0.0)?,
    arc([-1.5, 1.0], [-2.0, 1.0], [-2.0, 0.5], 0.0)?,
    line([-2.0, 0.5], [-2.0, -0.5], 0.0)?,
    arc([-2.0, -0.5], [-2.0, -1.0], [-1.5, -1.0], 0.0)?,
];
let corners = [[2.0, -1.0], [2.0, 1.0], [-2.0, 1.0], [-2.0, -1.0]];
let square = (0..4)
    .map(|i| line(corners[i], corners[(i + 1) % 4], 1.0))
    .collect::<Result<Vec<_>, _>>()?;

// The middle of each arc is parameter 0.5 of segments 1, 3, 5 and 7.
let middles = MatchPoints::new(
    [1, 3, 5, 7].iter().map(|&s| MatchPoint::new(s, 0.5)).collect(),
);
// The square is cut at its own corners: nothing changes.
let corner_points = MatchPoints::new((0..4).map(|s| MatchPoint::new(s, 0.0)).collect());
let cut = split_sections_at(&[rounded, square.clone()], &[middles, corner_points], tolerance)?;
assert_eq!((cut[0].len(), cut[1].len()), (4, 4));
assert_eq!(cut[1], square);

let lofted = loft(&cut, LoftOptions::default(), tolerance)?;
assert_eq!(lofted.pieces()[0].surfaces.len(), 4);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Lofts

`loft(&sections, options, tolerance)` gives a surface through a row of
sections. `sections` is `[section][segment]`: each section is a list of curves
that run end to start, every section has the same number of them, and segment
`s` of every section is one column of the loft. A section of one curve is the
usual case. The result is a `Loft`, which is a list of pieces:
`loft.pieces()` is a slice of `LoftPiece`, and a loft with no sharp section (see
[Sharp sections](#sharp-sections)) is exactly one piece, `loft.pieces()[0]`. A
`LoftPiece` has the fields:

- `surfaces`: one `NurbsSurface` per segment. `u` is the compatible curves'
  parameter (the first section's domain for that segment) and `v` runs over
  `[0, 1]` across the sections. The net index is `i * n_v + j`, and the first
  and last `j` are the first and last sections' control points and weights,
  copied bit for bit;
- `parameters`: the `v` of each section, the same for every surface, so
  neighbouring surfaces share their boundary bit for bit and have the same
  `v` knots. The first is exactly 0.0, the last exactly 1.0;
- `sections`: `[section][segment]`, the curves the loft passes through, as
  `make_compatible` returned them, with joints and seams made exact (below);
- `collapsed`: `CollapsedSides` (`new(v_start, v_end)`; the two fields are read
  directly), which ends are a single point
  (always `false` for `loft`; see [Ends at a point](#ends-at-a-point)).

Each segment's curves are made compatible with `make_compatible` (once per
segment), so the caller gives raw curves. The surface meets every section
within rounding. Every column of control points is interpolated through the
sections in weighted coordinates `(w x, w y, w z, w)` with one set of
parameters and one `v` knot vector (*The NURBS Book*, section 9.2), so a
circle is met as a circle even when the sections' weights differ, which
interpolating positions and weights one at a time would not do.

`LoftOptions` has two fields. `degree` across the sections is `None` for
`min(3, sections - 1)`, so 2, 3 and 4 sections give degrees 1, 2 and 3 and 5 or
more give 3; a degree you give must satisfy `1 <= degree <= sections - 1`
(equal is accepted) and be at most `nurbs::MAX_DEGREE`.
`parameterization` is `fit::Parameterization`, centripetal by default.

`LoftOptions`, `Loft` and `LoftPiece` are `#[non_exhaustive]`: build options from
`LoftOptions::default()` with `with_degree(degree)` and
`with_parameterization(parameterization)` (no struct literal), read a `Loft`
through `pieces()` and a `LoftPiece` through its fields.

The distance between two neighbouring sections, for the parameters and for the
check below, is the largest distance between corresponding control points of
their compatible curves, over every segment. So the sections' `v` depend on how
far they move, not on the weights.

A section of several segments must be joined: segment `s + 1` must start less
than the linear tolerance from where segment `s` ends (`gap >= linear` is
`SectionNotJoined`), and its first control point is then set to segment `s`'s
last, bit for bit. With two or more segments a section is closed if its last
segment ends less than the linear tolerance from where the first starts (the
last point is then set to the first one's start), and open otherwise; open and
closed sections together are `MixedClosure`, naming the lowest of each. A
single-segment section is open or closed as `make_compatible` judges.

`loft` fails with, in this order:

1. `TooFewSections`, for fewer than two sections;
2. `NoSegments`, if the first section has none;
3. `SegmentCountMismatch`, naming the first section with another count;
4. `InvalidDegree`;
5. the errors of `make_compatible`, segment by segment (they name the section,
   not the segment);
6. `SectionNotJoined`, section by section and joint by joint;
7. `MixedClosure`, from the seams;
8. `SectionsTooClose`, for the first pair of neighbouring sections whose
   distance is below the linear tolerance (a distance equal to it is accepted);
9. `Fit`, from the parameters and the knots, then segment by segment from the
   interpolation (the error does not name the segment or column);
10. `NonPositiveWeight`, naming the segment and the control point `i * n_v + j`
    of the first weight that is not above zero (or not finite), found before any
    coordinate is divided by it;
11. `Nurbs`, if the surface is refused.

```rust
use construct::{LoftOptions, loft};
use geometry::{Circle, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::NurbsCurve;

let tolerance = Tolerance::default();
// A quarter turn of radius `r` at height `h`, as a spline.
let arc = |r: f64, h: f64| -> Result<NurbsCurve, Box<dyn std::error::Error>> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance,
    )?;
    let range = ParameterRange::new(0.0, std::f64::consts::FRAC_PI_2)?;
    Ok(NurbsCurve::from_circle(&Circle::new(frame, r, range, tolerance)?)?)
};

// Three sections of one segment each: a flared bowl.
let sections = vec![vec![arc(1.0, 0.0)?], vec![arc(2.0, 1.0)?], vec![arc(3.0, 2.0)?]];
let bowl = loft(&sections, LoftOptions::default(), tolerance)?;

// No sharp section: one piece. One surface, degree 2 across three sections,
// `v` from 0 to 1.
assert_eq!(bowl.pieces().len(), 1);
let bowl = &bowl.pieces()[0];
assert_eq!(bowl.surfaces.len(), 1);
assert_eq!(bowl.surfaces[0].v_degree(), 2);
assert_eq!(bowl.parameters.len(), 3);

// The middle section is met: its start is at radius 2, height 1.
let u = bowl.surfaces[0].u_domain().start();
let point = bowl.surfaces[0].point_at(u, bowl.parameters[1])?;
assert!((point - Point3::new(2.0, 0.0, 1.0)).length() < 1e-12);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Sharp sections

A loft is smooth across its inner sections. To make a crease at one, give the
sections as `LoftSection`s and mark that one `sharp()`:
`loft_sections(&sections, options, tolerance)` then returns one `Loft` whose
`pieces()` are the parts between sharp sections, in order, with a crease between
neighbours. Sharp sections at inner indices `k1 < k2 < ...` of `n` sections give
the pieces `[0, k1]`, `[k1, k2]`, ..., `[km, n - 1]`; with none the `Loft` is one
piece, equal bit for bit to what `loft` returns.
`LoftSection::curves(segments)` is a section of curves, as `loft` takes them, and
`segments()` and `is_sharp()` read a section back.

A sharp section is the last section of one piece and the first of the next, and
there the two surfaces share their boundary: the last row of control points of
one is the first row of the other, bit for bit, with the same `u` knots, so it
can be one edge. For that, the curves of each segment are made compatible once
across every piece, so each piece carries knots from sections it does not pass
through. Each piece is then fitted alone: a piece of `m` sections has default
degree `min(3, m - 1)`, and its `parameters` come from its own distances and run
from exactly 0.0 to exactly 1.0. A degree you give must suit every piece
(`1 <= degree <= m - 1` for each), and `InvalidDegree` names the first piece
that fails by its section count.

A sharp section at either end is `SharpEndSection`: it is checked right after
`TooFewSections`, the first section before the last. `SectionNotJoined`,
`MixedClosure` and `SectionsTooClose` name sections by their index in the whole
row. `NonPositiveWeight` names the segment and not the piece.

```rust
use construct::{LoftOptions, LoftSection, loft_sections};
use geometry::{Circle, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::NurbsCurve;

let tolerance = Tolerance::default();
let arc = |r: f64, h: f64| -> Result<NurbsCurve, Box<dyn std::error::Error>> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance,
    )?;
    let range = ParameterRange::new(0.0, std::f64::consts::FRAC_PI_2)?;
    Ok(NurbsCurve::from_circle(&Circle::new(frame, r, range, tolerance)?)?)
};

// Three sections, the middle one sharp: a flare and a taper, with a crease
// where they meet.
let sections = vec![
    LoftSection::curves(vec![arc(1.0, 0.0)?]),
    LoftSection::curves(vec![arc(2.0, 1.0)?]).sharp(),
    LoftSection::curves(vec![arc(1.0, 2.0)?]),
];
let sharp = loft_sections(&sections, LoftOptions::default(), tolerance)?;
let pieces = sharp.pieces();

// Two pieces of two sections: each is a ruled surface, degree 1 across `v`.
assert_eq!(pieces.len(), 2);
assert_eq!(pieces[0].surfaces[0].v_degree(), 1);

// The sharp section is the end of the first piece and the start of the second.
let u = pieces[0].surfaces[0].u_domain().start();
let below = pieces[0].surfaces[0].point_at(u, 1.0)?;
let above = pieces[1].surfaces[0].point_at(u, 0.0)?;
assert!((below - Point3::new(2.0, 0.0, 1.0)).length() < 1e-12);
assert!((above - below).length() < 1e-12);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Ends at a point

The first or the last section of `loft_sections` may be `LoftSection::point(p)`
with a `Point3`: the surface closes to `p` the way a cone closes to its apex.
`LoftPiece::collapsed` says which ends are points, and the net row at such an end is
that point in every control point, bit for bit.

A point is left out of making the curves compatible and out of the joint and
closure checks (`MixedClosure` looks only at curve sections). After those, its row of
each segment is built from the curve section next to it: the same knots, the same
weights bit for bit (also the interior weights that are not 1, which a circle has),
and every control point at `p`. Its `CompatibleCurve` has `map.from == map.to`,
the segment's common domain, and `bound` and `knot_shift` of 0.0. The row takes
part in the distances like any other: the distance from a point to its neighbour
is the largest distance from `p` to a control point of the neighbour, and
`SectionsTooClose` refuses it under the linear tolerance (equal is accepted). So
a circle and a point make two sections, degree 1 across `v`, and the surface
`(1 - v) C(u) + v p`: the cone through the circle with apex `p`.

Only an end may be a point. A point anywhere else, sharp or not, is
`InnerPointSection` naming the lowest such index, checked right after
`SharpEndSection` (a point at an end marked sharp is `SharpEndSection`). A row of
two points has no curves to build from: `NoSegments`, as does a first curve
section with no segments. Errors that name sections by index use the index in the
whole row, except those of `make_compatible`, whose `index` counts the curve
sections only (one less after a first point).

```rust
use construct::{LoftOptions, LoftSection, loft_sections};
use geometry::{Circle, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::NurbsCurve;

let tolerance = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    tolerance,
)?;
let range = ParameterRange::new(0.0, std::f64::consts::FRAC_PI_2)?;
let base = NurbsCurve::from_circle(&Circle::new(frame, 2.0, range, tolerance)?)?;

// A circle of radius 2 and a point 3 above its centre: a cone.
let sections = vec![
    LoftSection::curves(vec![base]),
    LoftSection::point(Point3::new(0.0, 0.0, 3.0)),
];
let cones = loft_sections(&sections, LoftOptions::default(), tolerance)?;
let cone = &cones.pieces()[0];
assert!(cone.collapsed.v_end && !cone.collapsed.v_start);

// A point of the surface at height `3 v` is at radius `2 (1 - v)`.
let u = cone.surfaces[0].u_domain().start() + 0.3;
let point = cone.surfaces[0].point_at(u, 0.25)?;
assert!((point.z - 0.75).abs() < 1e-12);
assert!((point.x.hypot(point.y) - 1.5).abs() < 1e-12);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Tangent and curvature at a loft's ends

`loft_with_ends(&sections, &ends, options, tolerance)` is `loft_sections` with
the first and second `v` derivatives prescribed at the first and last sections.
`sections` are `LoftSection`s, as in [Sharp sections](#sharp-sections).
`ends` is a `LoftEnds`, built with `LoftEnds::default()` (both free) and
`with_first` / `with_last`, each taking an `EndDerivatives`: `new(first)` for
the tangent, and `.with_second(second)` to add the curvature. `LoftEnd`,
`EndDerivatives` and `LoftEnds` are `#[non_exhaustive]`; their fields can be
read. With both free it is `loft_sections`, bit for bit. These names are
provisional.

`first[s][i]` is one vector for each control point `i` of segment `s` of that
section, as you gave it to the loft (not the compatible curve). With the
segment's own knots `N_i` and weights `w_i`, the derivative at its parameter
`t` is `D(t) = sum N_i(t) w_i T_i / sum N_i(t) w_i`: the curve with the
section's knots and weights and your vectors as points. `second` has the same
shape for the second derivative, or is `None`. The loft's `S_v` and `S_vv`
along that end are then `D`, to rounding.

- The direction is `v` increasing at both ends, so at the last section the
  tangent points out of the loft. `v` runs over `[0, 1]`, so a vector's length
  is in model units for the whole loft: about the loft's span is a natural
  size.
- The derivatives are at the outer ends only: the start of the first piece and
  the end of the last. A sharp section is a crease with no condition, and a
  piece between sharp sections is what `loft_sections` gives.
- Each prescribed derivative is one condition of the piece it touches. A piece
  of `m` sections with `s` derivatives at its start and `e` at its end has the
  default degree `min(3, m + s + e - 1)`, so two sections with a tangent at
  each end give degree 3; with `s = e = 0` it is `loft_sections`' rule. A degree
  you give must be at most `m + s + e - 1` for every piece (`InvalidDegree`,
  naming that piece's `m`), and each end may have at most `degree - 1`
  derivatives (`TooManyEndDerivatives`).
- A section that is a point at an end takes no derivatives there
  (`EndOnPoint`): it has no control points to hang the vectors on. A point at
  the other end is fine.
- A first-derivative vector shorter than the linear tolerance is `ZeroTangent`
  (`length < linear`; equal passes). Second derivatives may be zero. Only the
  vectors you give are checked, not the field between them.
- Where segments of a section join, and at the seam of a closed section, the
  two vectors must be less than the linear tolerance apart
  (`gap >= linear` is `EndDerivativeNotJoined`); they are then made equal, bit
  for bit, so neighbouring surfaces still share their boundary.

`loft_with_ends` fails with, in this order: the errors of `loft_sections` down to
`SegmentCountMismatch`; then for the first end completely before the last, and
in each `EndOnPoint`, then the first derivatives before the second:
`EndDerivativeSegments`, then
`EndDerivativeCount` segment by segment, then `NonFiniteEndDerivative`, then
`ZeroTangent`; piece by piece `InvalidDegree`, then `TooManyEndDerivatives`; the errors of
`make_compatible`; `SectionNotJoined`, `MixedClosure`;
`EndDerivativeNotJoined`, joint by joint with the seam last; `SectionsTooClose`;
`Fit`, from the parameters and knots and from carrying the vectors to the
compatible curves (or `Nurbs` there); then the per-segment errors as `loft`.

```rust
use construct::{EndDerivatives, LoftEnds, LoftOptions, LoftSection, loft_with_ends};
use geometry::{Circle, Frame, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::NurbsCurve;

let tolerance = Tolerance::default();
// A quarter turn of radius 1 at height `h`, as a spline.
let arc = |h: f64| -> Result<NurbsCurve, Box<dyn std::error::Error>> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance,
    )?;
    let range = ParameterRange::new(0.0, std::f64::consts::FRAC_PI_2)?;
    Ok(NurbsCurve::from_circle(&Circle::new(frame, 1.0, range, tolerance)?)?)
};

// Two sections, the ends of a cylinder. The surface leaves each section along
// the axis, with the tangent `(0, 0, 2)` per unit of `v`, and no second
// derivative.
let first = arc(0.0)?;
let points = first.control_points().len();
let sections = [
    LoftSection::curves(vec![first]),
    LoftSection::curves(vec![arc(2.0)?]),
];
let up = vec![vec![Vector3::new(0.0, 0.0, 2.0); points]];
let still = vec![vec![Vector3::new(0.0, 0.0, 0.0); points]];
let end = EndDerivatives::new(up).with_second(still);
let ends = LoftEnds::default().with_first(end.clone()).with_last(end);

let tube = loft_with_ends(&sections, &ends, LoftOptions::default(), tolerance)?;

// Two sections and four derivatives: degree 3 by default.
let surface = &tube.pieces()[0].surfaces[0];
assert_eq!(surface.v_degree(), 3);
let u = surface.u_domain().start();
let d = surface.derivatives(u, 0.0, 2)?;
let s_v = d.get(0, 1).ok_or("no S_v")?;
let s_vv = d.get(0, 2).ok_or("no S_vv")?;
assert!((s_v - Vector3::new(0.0, 0.0, 2.0)).length() < 1e-9);
assert!(s_vv.length() < 1e-9);
# Ok::<(), Box<dyn std::error::Error>>(())
```

#### Taking the derivatives from a neighbouring surface

`end_derivatives_from_surface(end, section, neighbour, paths, across, options,
tolerance)` gives the `EndDerivatives` that make a loft leave a surface with the
same tangent plane and, with `options.curvature`, the same normal curvature. `section`
is the end section's segments and `end` says which end of the loft it is
(`LoftEnd::First` or `Last`). `neighbour` is any `Surface` and `paths[k]` is
segment `k` on it, a `Curve2` in the neighbour's `(u, v)` with the segment's own
parameter. `options` is an `EndSurfaceOptions` (`#[non_exhaustive]`, `Default`, `with_curvature(bool)`; the tangent only by default). `across` is the neighbour's `(du, dv)` per unit of the loft's `v`,
which increases at both ends: the neighbour lies where `-across` points at the
first end and where `across` points at the last. These names are provisional.

- The vectors are `a S_u + b S_v` and `a^2 S_uu + 2 a b S_uv + b^2 S_vv` for
  `across = (a, b)`, taken at each segment's Greville abscissae and carried to
  its control points. Beside a sphere, a cylinder or a plane they are exact to
  rounding; for a neighbour whose partials are not in the section's spline
  space they interpolate, and docs/enhancements.md has measured numbers.
- The partials come from the side the neighbour lies on, so a neighbour that
  ends at the section is read inside its domain; a component of `across` that
  is zero takes the plain side. A side outside the neighbour is its
  `SideOutOfDomain`.
- The section must lie on the neighbour at the sites: a gap of at least
  `tolerance.linear()` is `SectionOffSurface` (`gap < linear` passes). A wrong
  number of paths is `PathCountMismatch`; a zero or non-finite `across` is
  `InvalidDirection`; an empty `section` is `NoSegments`.
- It does not join segments or check a tangent's length: `loft_with_ends` does
  both.

```rust
use construct::{EndSurfaceOptions, LoftEnd, end_derivatives_from_surface};
use geometry::{Curve2, Frame, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};

let tolerance = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    tolerance,
)?;
// The plane z = 0 with u = x and v = y, below y = 0 where the loft starts.
let plane = Plane::new(frame, ParameterRange::new(-1.0, 3.0)?, ParameterRange::new(-1.0, 0.0)?, tolerance)?;
// The section is the line from (0, 0, 0) to (1, 0, 0); its path on the plane is (t, 0).
let section = NurbsCurve::new(
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
    vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
    vec![1.0, 1.0],
)?;
let path = Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), ParameterRange::new(0.0, 1.0)?)?;

// The loft leaves along +v (y), a quarter of a unit per unit of its `v`.
let ends = end_derivatives_from_surface(
    LoftEnd::First,
    &[section],
    &plane,
    &[&path as &dyn Curve2],
    Vector2::new(0.0, 0.25),
    EndSurfaceOptions::default().with_curvature(true),
    tolerance,
)?;
for vector in &ends.first[0] {
    assert!((*vector - Vector3::new(0.0, 0.25, 0.0)).length() < 1e-12);
}
assert!(ends.second.is_some());
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Building a body

Apart from `invert` (see [Turning a body inside out](#turning-a-body-inside-out))
and `transform` (see [Moving a body](#moving-a-body)), a body changes only
through its Euler operators. Each one checks its input
and either succeeds or leaves the body as it was. One that would attach at,
remove or move to another surface a corner marked with `set_collapsed_side` fails
with `TopologyError::CornerHasMarker`: take the marker off first with
`remove_collapsed_side`. The operators are:

| Operator | Method | Does |
|---|---|---|
| MVFS / KVFS | `make_vertex_face_shell` / `kill_vertex_face_shell` | Starts or removes a shell of one face bounded by one vertex. |
| MEV / KEV | `make_edge_vertex` / `kill_edge_vertex` | Adds or removes an edge to a new vertex. |
| MEF / KEF | `make_edge_face` / `kill_edge_face` | Splits a face in two with a new edge, or joins two. |
| KEMH / MEKH | `kill_edge_make_hole` / `make_edge_kill_hole` | Turns a bridge edge into a hole in a face, or joins a hole to the face's outer loop. |
| KFMRH / MFKRH | `kill_face_make_handle` / `make_face_kill_handle` | Turns a face into a hole in another face of its shell, adding a handle (a hole through the solid), or makes a hole a face again. See [Adding a handle](#adding-a-handle). |
| SEMV / JEKV | `split_edge_make_vertex` / `join_edges_kill_vertex` | Splits an edge in two at a new vertex, or joins the two edges at a vertex where only they meet. Both halves, and the joined edge, are new edges with new IDs. See [Splitting an edge](#splitting-an-edge). |
| — | `remove_face` / `cap_boundary` | Takes a face away and leaves its loop as a boundary of free halfedges, or puts a face on such a boundary. See [Opening and closing a boundary](#opening-and-closing-a-boundary). |
| — | `remove_faces` | Takes a set of faces away, with the edges and vertices only they used. A shell that falls apart becomes one shell per part. |
| — | `sew_edges` | Joins two free halfedges into one edge, merging the vertices at its ends; this can join two shells into one or add a handle. See [Sewing two free edges](#sewing-two-free-edges). |
| — | `cut_edge` | Cuts an edge in two along its length, the inverse of `sew_edges`: each side gets an edge of its own with a free twin, and vertices and the shell split only where they must. See [Cutting an edge](#cutting-an-edge). |

A `Corner` says where in a loop a new edge goes: `Corner::LoneVertex(loop)`
for a loop with no edges yet, or `Corner::Before(halfedge)` for the start of
that halfedge.

Every edge needs its curve and the p-curve of each halfedge on the surface of
the face it bounds. `EdgeGeometry` carries them. The p-curve has the same
parameter as the curve, so on a plane a line's p-curve is a `Line2` with unit
velocity over the same domain.

This builds a square sheet: one square face, with four free edges. The Euler
operators get there through a two-sided square, one face on each side of the
plane, and `remove_face` then takes the back face away. A two-sided square is a
valid body, but a finished sheet is stored with one side.

```rust
use geometry::{Frame, Line, Line2, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use std::sync::Arc;
use rcad_topology::{Body, Corner, EdgeGeometry, IdSource};

let t = Tolerance::default();
// The plane z = 0, with u along x and v along y.
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let side = geometry::ParameterRange::new(-10.0, 10.0)?;
let plane = Arc::new(Plane::new(frame, side, side, t)?);

// The line from `a` to `b`, with the same p-curve for both halfedges, since
// both are on this plane.
let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry, geometry::GeometryError> {
    let line = Line::between(a, b, t)?;
    let length = (b - a).length();
    let direction = Vector2::new((b.x - a.x) / length, (b.y - a.y) / length);
    let pcurve = Arc::new(Line2::new(
        Point2::new(a.x, a.y),
        direction,
        geometry::ParameterRange::new(0.0, length)?,
    )?);
    Ok(EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    })
};

let corners = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(1.0, 0.0, 0.0),
    Point3::new(1.0, 1.0, 0.0),
    Point3::new(0.0, 1.0, 0.0),
];
let mut body = Body::new(IdSource::new());

// MVFS: one face, bounded by the vertex at the first corner.
let outer = body.make_vertex_face_shell(corners[0], plane)?;

// MEV three times: a path along three sides. Each call returns the halfedge
// to the new vertex; the next edge starts at the corner before its twin.
let first = body.make_edge_vertex(
    Corner::LoneVertex(outer),
    corners[1],
    edge(corners[0], corners[1])?,
)?;
let mut last = first;
for i in 1..3 {
    let twin = body.halfedges().get(last)?.twin();
    last = body.make_edge_vertex(Corner::Before(twin), corners[i + 1], edge(corners[i], corners[i + 1])?)?;
}

// MEF: close the square from the last corner back to the first. With no
// `FaceGeometry`, the new face is on the same plane.
let twin = body.halfedges().get(last)?.twin();
let front = body.make_edge_face(
    Corner::Before(twin),
    Corner::Before(first),
    edge(corners[3], corners[0])?,
    None,
)?;

// The new face winds anticlockwise about the plane's normal, so it faces up.
// The other is the back: it winds the other way, so its normal points into
// the solid, which is what a sense of `false` says.
let back = body.halfedges().get(body.halfedges().get(front)?.twin())?.parent_loop();
let back = body.loops().get(back.ok_or("no face on that side")?)?.face();
body.set_face_sense(back, false)?;

assert_eq!(body.vertices().len(), 4);
assert_eq!(body.edges().len(), 4);
assert_eq!(body.faces().len(), 2);
assert!(body.validate(t).is_ok());

// Remove the back face, which frees its side of the four edges, and say that
// the body is a sheet.
body.remove_face(back)?;
body.set_kind(rcad_topology::BodyKind::Sheet);
assert_eq!(body.faces().len(), 1);
assert_eq!(body.halfedges().iter().filter(|(_, h)| h.parent_loop().is_none()).count(), 4);
assert_eq!(body.kind(), rcad_topology::BodyKind::Sheet);
assert_eq!((body.vertices().len(), body.edges().len()), (4, 4));
assert!(body.validate(t).is_ok());
# Ok::<(), Box<dyn std::error::Error>>(())
```

[`crates/topology/tests/box.rs`](../crates/topology/tests/box.rs) builds a
box this way, and
[`crates/topology/tests/cylinder.rs`](../crates/topology/tests/cylinder.rs) a
cylinder with a seam.

### Adding a handle

`kill_face_make_handle` is Mäntylä's KFMRH. It takes a face that has one loop
away and makes that loop a hole of another face of the same shell. The faces
count falls by one and the genus rises by one: a hole through the solid.
"Handle" here means genus + 1, not the arena `Handle`. Nothing is relinked, so
the rotation round each vertex does not change. The argument is a halfedge of
the loop, which fixes where the list of p-curves starts; with `None` the
halfedges keep their p-curves, which is right only if the two faces share a
surface. `make_face_kill_handle` is the inverse: it makes a hole of a face a
face of its own again, in the same shell. It refuses a loop that is not a hole
(`NotInnerLoop`), and a hole whose removal would leave the shell in two parts
(`ShellWouldSplit`). Neither operator joins or splits shells; faces of two
shells are `DifferentShells`.

On the two-sided square above, before its back face is removed, the front face
becomes a hole in the back:

```rust
# use geometry::{Frame, Line, Line2, Plane, Point2, Point3, Vector2, Vector3};
# use numeric::Tolerance;
# use std::sync::Arc;
# use rcad_topology::{Body, Corner, EdgeGeometry, IdSource};
# let t = Tolerance::default();
# let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0), t)?;
# let side = geometry::ParameterRange::new(-10.0, 10.0)?;
# let plane = Arc::new(Plane::new(frame, side, side, t)?);
# let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry, geometry::GeometryError> {
#     let line = Line::between(a, b, t)?;
#     let length = (b - a).length();
#     let direction = Vector2::new((b.x - a.x) / length, (b.y - a.y) / length);
#     let pcurve = Arc::new(Line2::new(Point2::new(a.x, a.y), direction, geometry::ParameterRange::new(0.0, length)?)?);
#     Ok(EdgeGeometry { curve: Arc::new(line), along: pcurve.clone(), against: pcurve })
# };
# let corners = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
# let mut body = Body::new(IdSource::new());
# let outer = body.make_vertex_face_shell(corners[0], plane)?;
# let first = body.make_edge_vertex(Corner::LoneVertex(outer), corners[1], edge(corners[0], corners[1])?)?;
# let mut last = first;
# for i in 1..3 {
#     let twin = body.halfedges().get(last)?.twin();
#     last = body.make_edge_vertex(Corner::Before(twin), corners[i + 1], edge(corners[i], corners[i + 1])?)?;
# }
# let twin = body.halfedges().get(last)?.twin();
# let front = body.make_edge_face(Corner::Before(twin), Corner::Before(first), edge(corners[3], corners[0])?, None)?;
// `front` is a halfedge of the new face; the back is on its twin's side.
let twin = body.halfedges().get(front)?.twin();
let back_loop = body.halfedges().get(twin)?.parent_loop().ok_or("free")?;
let back = body.loops().get(back_loop)?.face();
body.set_face_sense(back, false)?;

let hole = body.kill_face_make_handle(front, back, None)?;
assert_eq!(body.faces().len(), 1);
assert_eq!(body.loops().get(hole)?.face(), back);

// And back again: the hole becomes a face, in the same shell.
// The new face copies the sense of the face it leaves, the back, so the
// front's sense is set again.
let front_face = body.make_face_kill_handle(front, None)?;
body.set_face_sense(front_face, true)?;
assert_eq!(body.faces().len(), 2);
assert!(body.validate(t).is_ok());
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Opening and closing a boundary

`remove_face` takes a face away and leaves its outer loop as a cycle of free
halfedges, in the same order: a boundary. It returns the halfedge that the loop
named, and needs no IDs. `cap_boundary` is its inverse: it puts a new face on
the cycle that a free halfedge is in, taking the face's surface and one p-curve
for each halfedge of the cycle, in order from that halfedge along `next`.
`remove_faces` takes a set of faces, with those of their edges and vertices
that nothing left uses. It can remove a face with holes, a face with a seam,
or every face of a shell. A shell that falls apart becomes one shell for each
part: the part with the shell's first remaining face keeps the shell, and the
others get new shells, one ID each.

The open body passes `validate_structure()`. Once it is a sheet (`set_kind`, see
[Body kind](#body-kind)) it passes `validate()` too if its geometry is right; as
a solid, `validate()` reports a free edge. Nothing checks geometry in the
operators: the new face's surface and p-curves are the caller's. The new face's
sense is `true`, as MVFS gives; `set_face_sense` changes it.

A face is refused, with the body as it was, if it has a hole
(`FaceHasOtherLoops`), is a lone vertex (`LoopHasNoEdges`), is the only face of
its shell (`OnlyFaceOfShell`), has an edge whose other side is free or on the
same face, which would be left as a wire (`EdgeWouldBeWire`), or would leave two
free halfedges at one vertex (`PinchedBoundary`). `remove_faces` is the way
round the first four; of these five, it refuses only the last.

```rust
use geometry::{Frame, Line, Line2, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use std::sync::Arc;
use rcad_topology::{Body, Corner, EdgeGeometry, FaceGeometry, IdSource};

let t = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let side = geometry::ParameterRange::new(-10.0, 10.0)?;
let plane = Arc::new(Plane::new(frame, side, side, t)?);

// The line from `a` to `b` in the plane, as a p-curve.
let line2 = |a: Point3, b: Point3| -> Result<Line2, geometry::GeometryError> {
    let length = (b - a).length();
    Line2::new(
        Point2::new(a.x, a.y),
        Vector2::new((b.x - a.x) / length, (b.y - a.y) / length),
        geometry::ParameterRange::new(0.0, length)?,
    )
};
let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry, geometry::GeometryError> {
    let pcurve = Arc::new(line2(a, b)?);
    Ok(EdgeGeometry {
        curve: Arc::new(Line::between(a, b, t)?),
        along: pcurve.clone(),
        against: pcurve,
    })
};

// The two-sided square of "Building a body": two faces, four edges.
let corners = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(1.0, 0.0, 0.0),
    Point3::new(1.0, 1.0, 0.0),
    Point3::new(0.0, 1.0, 0.0),
];
let mut body = Body::new(IdSource::new());
let outer = body.make_vertex_face_shell(corners[0], plane.clone())?;
let first = body.make_edge_vertex(Corner::LoneVertex(outer), corners[1], edge(corners[0], corners[1])?)?;
let mut last = first;
for i in 1..3 {
    let twin = body.halfedges().get(last)?.twin();
    last = body.make_edge_vertex(Corner::Before(twin), corners[i + 1], edge(corners[i], corners[i + 1])?)?;
}
let twin = body.halfedges().get(last)?.twin();
let front = body.make_edge_face(Corner::Before(twin), Corner::Before(first), edge(corners[3], corners[0])?, None)?;
let back = body.halfedges().get(body.halfedges().get(front)?.twin())?.parent_loop();
let back = body.loops().get(back.ok_or("no face on that side")?)?.face();

// Take the back away: one face, one boundary of four free halfedges.
let boundary = body.remove_face(back)?;
assert_eq!(body.faces().len(), 1);
assert!(body.halfedges().get(boundary)?.parent_loop().is_none());
assert!(body.validate_structure(t).is_ok());

// Put a face back. One p-curve for each free halfedge, from `boundary` on.
let mut pcurves: Vec<Arc<dyn geometry::Curve2 + Send + Sync>> = Vec::new();
let mut at = boundary;
loop {
    let h = body.halfedges().get(at)?;
    let from = body.vertices().get(h.origin())?.position();
    let to = body.vertices().get(body.halfedges().get(h.next())?.origin())?.position();
    pcurves.push(Arc::new(line2(from, to)?));
    at = h.next();
    if at == boundary {
        break;
    }
}
let cap = body.cap_boundary(boundary, FaceGeometry { surface: plane, pcurves })?;
body.set_face_sense(cap, false)?;
assert_eq!(body.faces().len(), 2);
assert!(body.validate(t).is_ok());

// A shell with one face left cannot lose it: the front is refused, and the
// body stays as it was.
let _ = body.remove_face(cap)?;
let front_loop = body.halfedges().get(front)?.parent_loop().ok_or("free")?;
let front_face = body.loops().get(front_loop)?.face();
assert_eq!(
    body.remove_face(front_face),
    Err(rcad_topology::TopologyError::OnlyFaceOfShell)
);
assert_eq!(body.faces().len(), 1);
# Ok::<(), Box<dyn std::error::Error>>(())
```

[`crates/topology/tests/remove_face.rs`](../crates/topology/tests/remove_face.rs),
[`cap_boundary.rs`](../crates/topology/tests/cap_boundary.rs) and
[`remove_faces.rs`](../crates/topology/tests/remove_faces.rs) show each
refusal, the round trip on a box, a cylinder and a long loop, and the shells
that fall apart.

### Splitting an edge

`split_edge_make_vertex` puts a new vertex inside an edge, at a position the
caller gives, and takes the geometry of both halves: `first` from the start of
the old curve to the new vertex, `second` from there to its end. Both halves
are new edges, with new halfedges and new IDs, and the old edge's ID is gone;
each half's own halfedge is on the side of the old one. It returns the
halfedge that starts at the new vertex and runs the way the old curve did.
A free side stays free, and the p-curve given for it is not used. Both halves
keep the old edge's stored tolerance. Seven IDs are needed.

`join_edges_kill_vertex` is its inverse. Given a halfedge, it removes the
vertex that halfedge starts at and joins the two edges there into one new
edge, whose curve runs the way the halfedge does. The vertex must have exactly
two edge ends: a vertex of one edge is refused as `VertexHasOneEdge`, one of
more as `VertexHasOtherEdges`, and a closed edge alone at its vertex as
`ClosedEdge`. The new edge keeps the larger stored tolerance. Split then join
gives the body back, apart from the IDs of the edges and halfedges.

```rust
# use geometry::{Frame, Line, Line2, Plane, Point2, Point3, Vector2, Vector3};
# use numeric::Tolerance;
# use std::sync::Arc;
# use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, IdSource};
# let t = Tolerance::default();
# let frame = Frame::new(
#     Point3::new(0.0, 0.0, 0.0),
#     Vector3::new(0.0, 0.0, 1.0),
#     Vector3::new(1.0, 0.0, 0.0),
#     t,
# )?;
# let side = geometry::ParameterRange::new(-10.0, 10.0)?;
# let plane = Arc::new(Plane::new(frame, side, side, t)?);
# let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry, geometry::GeometryError> {
#     let length = (b - a).length();
#     let direction = Vector2::new((b.x - a.x) / length, (b.y - a.y) / length);
#     let range = geometry::ParameterRange::new(0.0, length)?;
#     let pcurve = Arc::new(Line2::new(Point2::new(a.x, a.y), direction, range)?);
#     Ok(EdgeGeometry {
#         curve: Arc::new(Line::between(a, b, t)?),
#         along: pcurve.clone(),
#         against: pcurve,
#     })
# };
# let corners = [
#     Point3::new(0.0, 0.0, 0.0),
#     Point3::new(1.0, 0.0, 0.0),
#     Point3::new(1.0, 1.0, 0.0),
#     Point3::new(0.0, 1.0, 0.0),
# ];
# let mut body = Body::new(IdSource::new());
# body.set_kind(BodyKind::Sheet);
# let outer = body.make_vertex_face_shell(corners[0], plane)?;
# let first = body.make_edge_vertex(Corner::LoneVertex(outer), corners[1], edge(corners[0], corners[1])?)?;
# let mut last = first;
# for i in 1..3 {
#     let twin = body.halfedges().get(last)?.twin();
#     last = body.make_edge_vertex(Corner::Before(twin), corners[i + 1], edge(corners[i], corners[i + 1])?)?;
# }
# let twin = body.halfedges().get(last)?.twin();
# let front = body.make_edge_face(Corner::Before(twin), Corner::Before(first), edge(corners[3], corners[0])?, None)?;
# let back = body.halfedges().get(body.halfedges().get(front)?.twin())?.parent_loop();
# let back = body.loops().get(back.ok_or("no face on that side")?)?.face();
# body.set_face_sense(back, false)?;
// The two-sided square above, with its back face turned: split its edge from
// corner 0 to corner 1 halfway.
let old = body.halfedges().get(first)?.edge();
let old_id = body.edges().id(old)?;
let middle = Point3::new(0.5, 0.0, 0.0);
let (a, b) = (corners[0], corners[1]);
let onward = body.split_edge_make_vertex(old, middle, edge(a, middle)?, edge(middle, b)?)?;
assert_eq!((body.vertices().len(), body.edges().len()), (5, 5));
assert!(body.edges().handle(old_id).is_err());
assert!(body.validate(t).is_ok());

// Join the halves again: one new edge from corner 0 to corner 1.
let joined = body.join_edges_kill_vertex(onward, edge(a, b)?)?;
assert_eq!((body.vertices().len(), body.edges().len()), (4, 4));
assert_eq!(body.vertices().get(body.halfedges().get(joined)?.origin())?.position(), a);
assert!(body.validate(t).is_ok());
# Ok::<(), Box<dyn std::error::Error>>(())
```

[`crates/topology/tests/split_edge.rs`](../crates/topology/tests/split_edge.rs)
shows the split and the join on every edge of a box and a cylinder (a seam and
closed edges among them), on a free edge, and with too few IDs.

### Sewing two free edges

`sew_edges(keep, gone, survivors, pcurve)` joins two free halfedges into one
edge. The halfedges on faces beside them become twins of `keep`'s edge, and
`keep`, `gone` and `gone`'s edge go. If `keep` runs from P to Q and `gone` from
Q' to P', P and P' become `survivors[0]` and Q and Q' become `survivors[1]`:
each survivor must be one of the two vertices at its end, and keeps its ID and
position, and the other vertex goes unless it is the same one. Where either
halfedge is closed, all four ends are one vertex, and both survivors must name
it. The caller says which halfedges pair up and which vertices survive; nothing
is compared by position, so sewing never searches for partners. A merged vertex
and the kept edge keep the larger stored tolerance. It returns `keep`'s twin.

The edge keeps `keep`'s curve. `gone`'s side gets `pcurve`, which must share
that curve's parameter; with `None` it keeps its own, which is right only if it
already does. Nothing else about geometry is checked.

Sewing two shells together makes one, which keeps the shell on `keep`'s side.
Within one shell, sewing two boundary cycles adds a handle, and sewing two
halfedges of one cycle splits it in two, unless they are next to each other:
then the fan round the vertex between them closes. Every case keeps
`V - E + F + B - (L - F) - 2(S - G) = 0`.

The checks run before any change: a stale handle, a halfedge on a face
(`NotFreeHalfEdge`), the same halfedge twice (`SameHalfEdge`), a survivor that
names `gone`'s vertex at the wrong end (`HalfEdgesRunSameWay`), and a survivor
that is not at its end (`VertexNotAtEnd`). Only the survivors can show that two
halfedges run the same way: naming `keep`'s own two vertices always passes.

```rust
# use geometry::{Frame, Line, Line2, Plane, Point2, Point3, Vector2, Vector3};
# use numeric::Tolerance;
# use std::sync::Arc;
# use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, HalfEdge, Handle, IdSource};
# let t = Tolerance::default();
# let frame = Frame::new(
#     Point3::new(0.0, 0.0, 0.0),
#     Vector3::new(0.0, 0.0, 1.0),
#     Vector3::new(1.0, 0.0, 0.0),
#     t,
# )?;
# let side = geometry::ParameterRange::new(-10.0, 10.0)?;
# let plane = Arc::new(Plane::new(frame, side, side, t)?);
# let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry, geometry::GeometryError> {
#     let length = (b - a).length();
#     let direction = Vector2::new((b.x - a.x) / length, (b.y - a.y) / length);
#     let range = geometry::ParameterRange::new(0.0, length)?;
#     let pcurve = Arc::new(Line2::new(Point2::new(a.x, a.y), direction, range)?);
#     Ok(EdgeGeometry {
#         curve: Arc::new(Line::between(a, b, t)?),
#         along: pcurve.clone(),
#         against: pcurve,
#     })
# };
# // A sheet of one face on the corners, anticlockwise about +z, with a free
# // boundary.
# let square = |body: &mut Body, c: [Point3; 4]| -> Result<(), Box<dyn std::error::Error>> {
#     let outer = body.make_vertex_face_shell(c[0], plane.clone())?;
#     let first = body.make_edge_vertex(Corner::LoneVertex(outer), c[1], edge(c[0], c[1])?)?;
#     let mut last = first;
#     for i in 1..3 {
#         let twin = body.halfedges().get(last)?.twin();
#         last = body.make_edge_vertex(Corner::Before(twin), c[i + 1], edge(c[i], c[i + 1])?)?;
#     }
#     let twin = body.halfedges().get(last)?.twin();
#     let front = body.make_edge_face(Corner::Before(twin), Corner::Before(first), edge(c[3], c[0])?, None)?;
#     let back = body.halfedges().get(body.halfedges().get(front)?.twin())?.parent_loop();
#     body.remove_face(body.loops().get(back.ok_or("no face on that side")?)?.face())?;
#     Ok(())
# };
# let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
# let free = |body: &Body, from: Point3, to: Point3| -> Option<Handle<HalfEdge>> {
#     let position = |h: Handle<HalfEdge>| {
#         let origin = body.halfedges().get(h).ok()?.origin();
#         Some(body.vertices().get(origin).ok()?.position())
#     };
#     body.halfedges().iter().find_map(|(h, halfedge)| {
#         let to_here = position(halfedge.twin());
#         (halfedge.parent_loop().is_none() && position(h) == Some(from) && to_here == Some(to))
#             .then_some(h)
#     })
# };
// Two unit squares side by side, in two shells, each with a free boundary.
let mut body = Body::new(IdSource::new());
body.set_kind(BodyKind::Sheet);
let (b, c) = (at(1.0, 0.0), at(1.0, 1.0));
square(&mut body, [at(0.0, 0.0), b, c, at(0.0, 1.0)])?;
square(&mut body, [b, at(2.0, 0.0), at(2.0, 1.0), c])?;
assert_eq!((body.vertices().len(), body.edges().len(), body.shells().len()), (8, 8, 2));

// Along x = 1, the first square's free halfedge runs down and the second's up.
let keep = free(&body, c, b).ok_or("no free halfedge")?;
let gone = free(&body, b, c).ok_or("no free halfedge")?;
let survivors = [
    body.halfedges().get(keep)?.origin(),
    body.halfedges().get(body.halfedges().get(keep)?.twin())?.origin(),
];
// The kept edge's curve runs from b to c; the second square's side gets a
// p-curve with its parameter.
let sewn = body.sew_edges(keep, gone, survivors, Some(edge(b, c)?.along))?;
assert_eq!((body.vertices().len(), body.edges().len(), body.shells().len()), (6, 7, 1));
assert_eq!(body.halfedges().get(sewn)?.origin(), survivors[1]);
assert!(body.validate(t).is_ok());
# Ok::<(), Box<dyn std::error::Error>>(())
```

[`crates/topology/tests/sew_edges.rs`](../crates/topology/tests/sew_edges.rs)
works through each case with its counts, and sews a torus from one square;
[`sew_edges_boundaries.rs`](../crates/topology/tests/sew_edges_boundaries.rs)
shows each refusal and the order of the checks.

### Cutting an edge

`cut_edge(keep)` cuts the edge of `keep` in two along its length, undoing a
sew. The halfedge across from `keep` moves to a new edge, and each edge gets a
new free halfedge as its twin. `keep`'s edge keeps its ID, curve and tolerance;
the new edge shares the curve and copies the tolerance. It returns the new
edge's free halfedge, which runs the way `keep` does. No p-curve changes, so
the cut takes no geometry.

A vertex splits only where it must, each new one copying the position and
stored tolerance: an end of an open edge with faces all round it stays one
vertex, an end on a boundary splits in two, and the vertex of a closed edge
splits in two, or three on a boundary. The part with `keep`'s start keeps the
vertex there, and so does the part with its end if the edge was open. If the
edge was the only one joining two parts of a shell, the part with `keep`'s face
keeps the shell and the other moves to a new one. Every case keeps
`V - E + F + B - (L - F) - 2(S - G) = 0`.

The checks run before any change: a stale handle, a free `keep`
(`FreeHalfEdge`), and a free halfedge across from it (`EdgeWouldBeWire`). A cut
needs up to six IDs: the edge, its two halfedges, up to two vertices and a
shell. If they run out, the body is as it was.

To sew the edge again, pass `keep`'s new twin as `keep`, the halfedge returned
as `gone`, `keep`'s vertices end first as survivors, and no p-curve.

```rust
# use geometry::{Frame, Line, Line2, Plane, Point2, Point3, Vector2, Vector3};
# use numeric::Tolerance;
# use std::sync::Arc;
# use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, HalfEdge, Handle, IdSource};
# let t = Tolerance::default();
# let frame = Frame::new(
#     Point3::new(0.0, 0.0, 0.0),
#     Vector3::new(0.0, 0.0, 1.0),
#     Vector3::new(1.0, 0.0, 0.0),
#     t,
# )?;
# let side = geometry::ParameterRange::new(-10.0, 10.0)?;
# let plane = Arc::new(Plane::new(frame, side, side, t)?);
# let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry, geometry::GeometryError> {
#     let length = (b - a).length();
#     let direction = Vector2::new((b.x - a.x) / length, (b.y - a.y) / length);
#     let range = geometry::ParameterRange::new(0.0, length)?;
#     let pcurve = Arc::new(Line2::new(Point2::new(a.x, a.y), direction, range)?);
#     Ok(EdgeGeometry {
#         curve: Arc::new(Line::between(a, b, t)?),
#         along: pcurve.clone(),
#         against: pcurve,
#     })
# };
# // A sheet of one face on the corners, anticlockwise about +z, with a free
# // boundary.
# let square = |body: &mut Body, c: [Point3; 4]| -> Result<(), Box<dyn std::error::Error>> {
#     let outer = body.make_vertex_face_shell(c[0], plane.clone())?;
#     let first = body.make_edge_vertex(Corner::LoneVertex(outer), c[1], edge(c[0], c[1])?)?;
#     let mut last = first;
#     for i in 1..3 {
#         let twin = body.halfedges().get(last)?.twin();
#         last = body.make_edge_vertex(Corner::Before(twin), c[i + 1], edge(c[i], c[i + 1])?)?;
#     }
#     let twin = body.halfedges().get(last)?.twin();
#     let front = body.make_edge_face(Corner::Before(twin), Corner::Before(first), edge(c[3], c[0])?, None)?;
#     let back = body.halfedges().get(body.halfedges().get(front)?.twin())?.parent_loop();
#     body.remove_face(body.loops().get(back.ok_or("no face on that side")?)?.face())?;
#     Ok(())
# };
# let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
# let free = |body: &Body, from: Point3, to: Point3| -> Option<Handle<HalfEdge>> {
#     let position = |h: Handle<HalfEdge>| {
#         let origin = body.halfedges().get(h).ok()?.origin();
#         Some(body.vertices().get(origin).ok()?.position())
#     };
#     body.halfedges().iter().find_map(|(h, halfedge)| {
#         let to_here = position(halfedge.twin());
#         (halfedge.parent_loop().is_none() && position(h) == Some(from) && to_here == Some(to))
#             .then_some(h)
#     })
# };
// Two unit squares side by side, sewn into one shell along x = 1.
let mut body = Body::new(IdSource::new());
body.set_kind(BodyKind::Sheet);
let (b, c) = (at(1.0, 0.0), at(1.0, 1.0));
square(&mut body, [at(0.0, 0.0), b, c, at(0.0, 1.0)])?;
square(&mut body, [b, at(2.0, 0.0), at(2.0, 1.0), c])?;
let keep = free(&body, c, b).ok_or("no free halfedge")?;
let gone = free(&body, b, c).ok_or("no free halfedge")?;
let ends = [
    body.halfedges().get(keep)?.origin(),
    body.halfedges().get(body.halfedges().get(keep)?.twin())?.origin(),
];
let sewn = body.sew_edges(keep, gone, ends, None)?;
assert_eq!((body.vertices().len(), body.edges().len(), body.shells().len()), (6, 7, 1));

// Cutting the sewn edge splits both its vertices and the shell again.
let cut = body.cut_edge(sewn)?;
assert_eq!((body.vertices().len(), body.edges().len(), body.shells().len()), (8, 8, 2));
assert!(body.validate(t).is_ok());

// Sewing the two free halfedges again joins them back.
let twin = body.halfedges().get(sewn)?.twin();
let (start, end) = (body.halfedges().get(sewn)?.origin(), body.halfedges().get(twin)?.origin());
assert_eq!(body.sew_edges(twin, cut, [end, start], None)?, sewn);
assert_eq!((body.vertices().len(), body.edges().len(), body.shells().len()), (6, 7, 1));
assert!(body.validate(t).is_ok());
# Ok::<(), Box<dyn std::error::Error>>(())
```

[`crates/topology/tests/cut_edge.rs`](../crates/topology/tests/cut_edge.rs)
works through each case with its counts, what the new edge gets, and the IDs;
[`cut_edge_boundaries.rs`](../crates/topology/tests/cut_edge_boundaries.rs)
shows each refusal and the number of IDs each cut needs.

## Reading a body

Entities refer to each other by `Handle`, which is valid only within the body
that made it. `body.vertices()`, `halfedges()`, `edges()`, `loops()`,
`faces()` and `shells()` look them up, and each entity's methods follow the
links: a halfedge's `twin()`, `next()`, `prev()`, `origin()`, `edge()` and
`parent_loop()`; a loop's `face()` and `boundary()`; a face's `outer_loop()`,
`inner_loops()` and `surface()`. A halfedge's `parent_loop()` and `pcurve()` are
`None` if there is no face on its side of the edge: a free halfedge, on an
open boundary. `remove_face` and `remove_faces` make them (see "Opening and
closing a boundary"). The Euler operators refuse one with
`TopologyError::FreeHalfEdge`, and `Body::record` saves it with no loop and no
p-curve.

For anything that must outlive a rebuild, use the `StableId` from
`body.vertices().id(handle)` and the like. IDs come from an `IdSource`, and a
body never gives one out twice.

## Checking a body

`validate(tolerance)` is for a finished body. It checks that the links agree,
that the counts satisfy the Euler-Poincaré formula, that each shell is
connected, that every position is finite, that no stored tolerance is above the
growth limit (see [Growth limit](#growth-limit)), and that vertex coincidence
is transitive (see [Coincidence](#coincidence)). It also checks
that each loop winds the right way in its face's (u, v) space: an outer loop
anticlockwise about the outward normal, and a hole clockwise. The winding is
decided from the p-curves' (u, v) positions. A loop of straight edges is
decided exactly; one that encloses no area, such as a face with a spur, fails
with `Fault::DegenerateLoop`. A loop of one `Circle2` or `Ellipse2` edge is
judged by the way it turns. Any other loop of `Line2`, `Circle2`, `Ellipse2`
and `NurbsCurve2` pieces, such as a slot or a half disc, is judged by its signed
area with a bound on rounding: an area no larger than its bound fails with
`Fault::LoopTooThin`, so a loop that cannot be certified is refused, never judged the wrong way. A
spline whose area cannot be had (overflow, or weights too far apart) counts as
too thin. A loop with a p-curve of any other type, which has no record, and a
loop with no edges are skipped, not failed. Where a side of the face is collapsed to a
point, as at a cone's apex or a sphere's pole, the loop follows the path of the
marker set there with `set_collapsed_side`. The path is one more piece of the
loop and may be of any of those four types; a curved one adds its area. A path
of another type leaves the loop skipped. A whole sphere without its markers encloses no area in (u, v)
and fails with `Fault::DegenerateLoop`. It does not check
that edges lie on their faces' surfaces; `validate_geometry` does (see
[Geometric validity](#geometric-validity)).

Which way is outward is the face's sense. `Face::same_sense()` is `true` if
the surface normal points out of the solid and `false` if it points in. Faces
start with `true`, a face made by splitting another takes the sense of the one
it split, and `Body::set_face_sense(face, sense)` changes it. Setting the
sense does not rewind the loops; `validate()` reports a face whose loops and
sense disagree, with `Fault::WrongLoopWinding`.

A body that is part-built has no winding to check yet: a face with a spur has
no area. Check it with `validate_structure(tolerance)`, which is `validate`
without the winding check. `Body::from_record` uses it too, so that a record
saved before faces had a sense still loads. Call `validate` on a loaded body
that should be finished.

Both accept free halfedges that keep these rules: a free halfedge is in a
closed cycle of free halfedges (`Fault::BoundaryNotClosed`), its twin is on a
face (`Fault::WireEdge`), and at most one free halfedge starts at a vertex
(`Fault::PinchedBoundary`). Each cycle counts as one more face in the
Euler-Poincaré formula, `V - E + F + B - (L - F) - 2(S - G) = 0`, in the shell
of the face beside it. Nothing checks where a free halfedge lies.

### Geometric validity

`validate_geometry(tolerance)` asks what `validate` leaves out: whether the
shapes of a body fit one another, and whether a solid is the right way out. It
runs `validate` first, and returns its error as `GeometricError::Structure`.
Then it checks, each over the whole body before the next, and returns the first
fault, for checks 1 to 6 as a `GeometricError::Misfit`:

1. each p-curve has exactly its edge's parameter range
   (`MisfitKind::PcurveRange`);
2. each p-curve stays in its surface's (u, v) domain, ends included
   (`MisfitKind::PcurveOutsideSurface`);
3. each edge's vertices are at the ends of its curve, at the larger of the
   vertex's and the edge's tolerances (`MisfitKind::VertexOffCurve`);
4. the surface at each p-curve is at the curve, at the edge's tolerance plus
   an allowance for rounding (`MisfitKind::PcurveOffCurve`);
5. in each loop, each p-curve ends where the next begins, at the largest of
   the tolerances of the vertex at the corner and of the two edges
   (`MisfitKind::PcurvesApart`). The gap in (u, v) is scaled to millimetres
   by the surface's first derivatives at the end of the first p-curve. It is
   not taken in space: on a cylinder, two points a whole turn apart in `u`
   are one point in space, and the loop does not close. A seam is no such
   gap, as each side of the loop meets the seam's p-curve on its own side.
   At a collapsed side the first derivatives hide any gap, so there it is
   scaled at every sample of the p-curves too: the p-curves before and after a
   marker must meet the two ends of its path. A marker that is missing or the
   wrong way round is `PcurvesApart`;
6. the path of each marker stays in the surface's domain
   (`MisfitKind::PcurveOutsideSurface`), and the surface along it stays at the
   vertex (`MisfitKind::CollapsedSideOffVertex`): all of it strictly within the
   vertex's own tolerance. A looser edge beside it does not count. The entity is
   the halfedge the marker is on, and the parameter is where it starts;
7. every shell of a solid has a positive volume, as `signed_shell_volume` gives
   it (see [Which way out a shell is](#which-way-out-a-shell-is)). A negative
   one is `GeometricError::ShellInsideOut`, with the shell and its volume. One
   that is no larger than its error, or that cannot be measured, is
   `GeometricError::ShellUndecided`, with the shell and the reason: neither
   valid nor inside out. A sheet is not judged. Until cavities are modelled
   every shell is taken for an outer one, so the wall of a cavity is
   `ShellInsideOut`. Two shells that cross, or one inside another that faces
   outward, are not found.

A `Misfit` has the same fields for every kind: the `entity` where it was
noticed, the `distance` (in millimetres, or in parameter units for the first
two kinds) and the `parameter` of the edge's curve. For `PcurvesApart` the
entity is the halfedge that ends at the corner, and the parameter is where it
ends. A comparison of positions
is strict, so a distance exactly at the tolerance is a fault; the range and the
domain have no tolerance. Check 4 allows for rounding on top of the edge's
tolerance: `64 * f64::EPSILON` times the largest coordinate of the curve's
point, taken as at least 1, so about `1.4e-14` mm near the origin and `1.4e-8`
mm at 1 km. An edge storing the next `f64` above a distance worked out another
way, as an import stores it, then passes at the kernel's tolerance. So does an edge that
stores the next `f64` above the bound that `fit_pcurve` or `pcurve_error_bound` gives,
which can be equal to the distance. Checks 3,
5 and 6 have no allowance. Checks 2 and 4, and check 5 at a collapsed side,
sample each smooth piece of the edge at `Body::GEOMETRY_SAMPLES_PER_PIECE` (16)
equal steps, so a bump between two samples is missed. Check 6 misses none on a
straight path at constant `u` or `v`, which every pole and apex has: the farthest
point of a circle has a closed form, and a spline side is bounded from its
control points, so one too close to the tolerance to be decided is refused. Any
other path is sampled. A stored tolerance over the growth limit is found by
`validate`, so it comes back as `GeometricError::Structure` with
`Fault::ToleranceTooLoose`. A face that crosses itself or another is not found:
that is for phase 5.

```rust
use numeric::Tolerance;
use test_bodies::{block, world};

let t = Tolerance::default();
let body = block([2.0, 3.0, 5.0], &world(), t)?.body;
assert_eq!(body.validate_geometry(t), Ok(()));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Turning a body inside out

`body.invert()` turns the whole body inside out in one step: every face's
sense flips and every loop, free cycles included, runs the other way. Each
halfedge stays on its face with its p-curve, but it now starts where its twin
started, and its `next` and `prev` are exchanged. An edge's own halfedge and a
vertex's outgoing halfedge become their twins. Curves, surfaces and p-curves
are not touched, and every entity keeps its handle and its ID. A marker set with
`set_collapsed_side` stays at its corner: it moves to the halfedge that now
starts there, and its direction is flipped. Inverting twice gives the body back,
bit for bit in its record.

Only a whole body can be inverted. Flipping the senses with `set_face_sense`
alone leaves the loops as they were, and `validate()` then fails with
`Fault::WrongLoopWinding`. An inverted solid describes the space outside it, so
it is a step inside an operation, not a result. It passes `validate()`, which
does not say which side is outside. `validate_geometry` does, and refuses it with
`GeometricError::ShellInsideOut` (before release 8 it passed). `invert` fails
only with `TopologyError::StaleHandle`, when a link it follows is not in the
body, and then changes nothing.

```rust
use numeric::Tolerance;
use test_bodies::{block, world};
use rcad_topology::Fault;

let t = Tolerance::default();
let mut body = block([1.0, 2.0, 3.0], &world(), t)?.body;
let before = body.record()?;

body.invert()?;
assert!(body.validate(t).is_ok());
assert_ne!(body.record()?, before);

body.invert()?;
assert_eq!(body.record()?, before);

// Flipping the senses alone is not an inversion: the loops now wind the
// wrong way for them.
let faces: Vec<_> = body.faces().iter().map(|(handle, _)| handle).collect();
for face in faces {
    let sense = body.faces().get(face)?.same_sense();
    body.set_face_sense(face, !sense)?;
}
assert_eq!(body.validate(t).unwrap_err().fault, Fault::WrongLoopWinding);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Moving a body

`body.transform(&transform, tolerance)` moves every vertex, curve and surface
by a `RigidTransform` (see [Moving things](#moving-things)). The structure,
every handle and ID, the kind, the tolerances stored on vertices and edges and
the p-curves all stay as they were: a rigid move keeps each shape's parameter.
Faces that shared a surface still share one. The identity gives the body back
bit for bit.

The body must stay inside the dynamic range of the tolerance model: every
coordinate of every moved vertex must be strictly less than
`1e11 * tolerance.linear()` from the origin, which is `1000000.0000000001` mm
for the default tolerance. Exactly at that value is refused. The limit is on
where the body lands, not on the translation, so a body far out can be turned
about its own centre. A body that would land at or past it, or a curve or
surface too large to move, is `TopologyError::TooFarFromOrigin`, and the body
is left as it was: every moved shape is made before any is stored.

```rust
use geometry::{Frame, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use test_bodies::{block, world};
use rcad_topology::TopologyError;

let t = Tolerance::default();
let mut body = block([2.0, 3.0, 5.0], &world(), t)?.body;
let corners = |body: &rcad_topology::Body| -> Vec<Point3> {
    body.vertices().iter().map(|(_, v)| v.position()).collect()
};
let before = corners(&body);

// 10 mm along x and a quarter turn about z: (x, y, z) goes to (10 - y, x, z).
let go = RigidTransform::new(Frame::new(
    Point3::new(10.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(0.0, 1.0, 0.0),
    t,
)?);
body.transform(&go, t)?;
for (p, q) in before.iter().zip(corners(&body)) {
    assert_eq!(q, Point3::new(10.0 - p.y, p.x, p.z));
}
assert!(body.validate(t).is_ok());
assert!(body.validate_geometry(t).is_ok());

// Too far: nothing moves.
let record = body.record()?;
let away = RigidTransform::new(Frame::new(
    Point3::new(2e6, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?);
assert_eq!(body.transform(&away, t), Err(TopologyError::TooFarFromOrigin));
assert_eq!(body.record()?, record);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Area

`body.face_area(face, &options)`, `body.shell_area(shell, &options)` and
`body.area(&options)` give the area of a face, a shell and the whole body, in
mm², as a `Measure`: `value()` and `error()`, the most the exact area can be
from it. The area is an integral on the exact surfaces, not a sum over a mesh:
Green's theorem turns the integral of `|S_u × S_v|` over a face's region in
`(u, v)` into one along its loops. A seam needs no special
case. A side collapsed to a point is followed along the path of its marker
(`set_collapsed_side`). At constant `v`, as at the pole of a sphere or the apex
of a cone, the path adds nothing and the result is the same without a marker. At
constant `u` the step left by a missing marker is closed like any other (below),
but not one of more than half a turn of a surface that closes on itself in `v`,
which is taken as no gap: there the marker is needed, and without it the result
can be wrong and the error does not show it. A sheet or an open shell has an
area. A face whose loops
wind the other way for its sense has a negative one.

On a surface with breaks, such as a spline's knot lines, each p-curve is cut
where it crosses one, also where it turns back past one. Two kinds of spline
p-curve may be left uncut within a sixteenth of a piece, and the error may then
not show how far off the result is: one of degree 3 or more that turns back
twice there, and one of degree 4 or more that turns back once there and is level
in `u` or `v` at both ends of that sixteenth.

`MeasureOptions` has `Default` and setters. `with_error(e)` is the largest
error to accept, in mm²: a result whose error is `<=` it is returned. A shell
or a body first gives each face an equal share, and is returned too if the
faces' errors add up to no more than the whole, whether or not each met its
share (before release 5 it failed then). `with_max_points(n)`
is the most Gauss-Legendre points per piece, at least 8. Counts of 4, 8, 16 and
so on are tried, and the error is the change from the previous count plus a
bound on rounding, so a count of 8 is the least that gives one. If `max_points`
does not reach the target, the result is
`MeasureError::ErrorNotReached(best)`, with the best measure found: for a face,
the one of smallest error over the counts tried. For a shell or a body it is
the sum of every face's best measure, whose error is above the whole target; a
sum that meets it is returned as `Ok`. Any other error from a face
fails the whole.

```rust
use numeric::Tolerance;
use test_bodies::{block, world};
use rcad_topology::MeasureOptions;

let made = block([1.0, 2.0, 3.0], &world(), Tolerance::default())?;
let area = made.body.area(&MeasureOptions::default().with_error(1e-9))?;
assert!((area.value() - 22.0).abs() <= area.error());
# Ok::<(), Box<dyn std::error::Error>>(())
```

A loop whose p-curves do not quite meet in `(u, v)`, as a boolean of bodies
that miss each other by under a tolerance can leave one, is closed for an area
or a volume by the straight segment from each p-curve's end to the next one's
start. A step of more than half a domain round a surface that closes on itself
goes round the surface. The error still does not cover p-curves that are off
their edges by less than the tolerance, so that faces do not quite meet. A
volume takes what is between them times its distance from the origin. For two
boxes of 1.5 to 36 mm sides that nearly miss, a vertex or an edge of one near a
face or an edge of the other, the largest differences found from the volume of
the exact boxes were, about 1 m out, 2e-8 mm³ at the default tolerance and
1.5e-4 mm³ at a tolerance of 2^-10 mm, and within 8 mm of the origin 5e-10 and
5e-6 mm³. These are the largest of random samples and not bounds. About 1 m out
the errors returned were up to 7e-10 mm³ for sides of 1.5 to 6 mm and 2.3e-8 mm³
for sides of 9 to 36 mm. It grows with the distance from the origin and, faster
than in proportion, with the tolerance. Measure near the origin where that
matters. Areas are off too: for intersections of two boxes at general angles
the largest differences found in samples, not a bound, were about 4e-8 mm² at a
tolerance of 1e-5 mm and 6e-5 mm² at 2^-10 mm, against returned errors of about
2e-12 mm². The samples leave out boxes tilted against each other by about a
tolerance over their size, where the boolean itself drops slivers within
tolerance.
`signed_shell_volume` does not add the segments.

An ordinary oblique cut is off by far more than those boxes. For a cylinder of
radius `r` and height `3r`, cut through its middle by a plane tilted towards +y,
the volume about 1.6 m from the origin was off by 6e-4 mm³ for `r` = 1 mm and a
tilt of 0.3 rad, 1.1e-2 mm³ for `r` = 10 mm and 45 degrees, and 9e-2 mm³ for
`r` = 50 mm and 0.3 rad, all at the default tolerance, and by 0.16 mm³ for
`r` = 1 mm at a tolerance of 2^-10 mm. Other directions of the tilt give other
amounts. The error returned does not cover it. To measure such a body, copy it
with `Body::duplicate`, move the copy home with `Body::transform` and measure
the copy. That leaves a far smaller difference, which the error returned may
still not cover.

### Volume

`body.volume(&options)`, `body.shell_volume(shell, &options)` and
`body.face_volume(face, &options)` give the volume of a body and of a shell, in
mm³, and the contribution of a face. They take the same `MeasureOptions` and
give the same `Measure` and errors as the area. The volume is the sum over the
faces of `(1/3) ∫ p · n dA`, by the divergence theorem, taken as the same
integrals along the loops. It is negative for a body turned inside out.

The volume of a body or a shell and the contribution of a face are all about
the origin of the model, so a body far from it has large terms and reports a
larger error. Only the sum over a closed shell does not depend on the origin;
the contribution of one face, or of a face on an open shell or a sheet, is not
a volume. A sheet, and a solid or
shell with a free halfedge, has none, and `volume` and `shell_volume` fail with
`MeasureError::NoVolume`. The options are checked first.

The default target is an absolute 1e-6 mm³, and the error includes a bound on
rounding that grows with the volume. A body of about 1e8 mm³ or more can
therefore fail with `ErrorNotReached`, as a cube 700 mm on a side does, although
the value is right to about 1e-15 of itself. Pass a target that fits the size of
the body with `with_error`.

```rust
use numeric::Tolerance;
use test_bodies::{block, world};
use rcad_topology::MeasureOptions;

let made = block([1.0, 2.0, 3.0], &world(), Tolerance::default())?;
let volume = made.body.volume(&MeasureOptions::default().with_error(1e-9))?;
assert!((volume.value() - 6.0).abs() <= volume.error());
# Ok::<(), Box<dyn std::error::Error>>(())
```

#### Which way out a shell is

`body.signed_shell_volume(shell)` gives the volume of a shell only as accurately
as its sign needs: positive if its faces point out of it, negative if they point
in, as for the wall of a cavity. It takes no options. It adds points until the
error is at most an eighth of the volume it finds, or until more points do not
help, so a thin plate is measured as finely as it needs and a cube is quick. The
error of a result is always less than its size. A volume no larger than its error
has no known sign and is `MeasureError::ErrorNotReached`, with that measure. The
number itself is only good for the sign: use `shell_volume` for a volume to a
target.

A good solid can still come out undecided. `validate_geometry`, `extrude_solid`
and `revolve_solid` then refuse it with `GeometricError::ShellUndecided`, which
does not say that the shape is bad. Two things lead to it:

- **A spline with weights far apart.** It runs most of its way within a small
  part of its parameters. The error allows for what the points miss there, and
  points are added, up to 128 a piece. How far apart is too far depends on the
  shape. For most shapes it starts at about 1000 times. For a prism whose base is
  long and thin it starts sooner: at a few hundred times if the base is 1000
  times as long as wide, and at about 100 if it is 100,000 times.
- **A solid with next to no thickness.** The error covers the rounding of the
  coordinates, which grows with the distance from the origin of the model and
  with the length of the solid. At 1 m a plate or a needle is decided down to
  less than 1e-10 mm. A spline face needs more if its lines of constant `u` and
  of constant `v` both run nearly along its length: a few billionths of the
  length. A thin ring or part turn with a large radius and far from the origin
  is undecided much sooner than a plate. A section 0.0001 mm wide and 0.00003 mm
  high, 1 m in radius and 10 m up the axis, is refused by `revolve_solid` at the
  default tolerance, by a full turn and by 6.2 radians.

It measures about a vertex of the shell, not about the origin of the model, and
in a box turned to fit the shell. So a long thin solid needs no more points than
a cube does. The error does not cover p-curves that are off their edges by less
than the tolerance. They cannot turn the sign of a convex shell, but they can
that of a thin ring: one of radius 100 mm and width 1 mm, if it is thinner than
about 0.0013 mm and all its p-curves are off the wrong way by the default
tolerance.

The time goes with the number of pieces that knots cut the faces into. A spline
face with knots in both directions has one for each cell between them. In a
release build a solid between two bicubic faces takes 0.4 ms with one span each
way, 18 ms with 10 by 10 and 1.6 s with 100 by 100, and many times that if the
weights are far apart. `validate_geometry` takes that long too, and so does
everything that calls it.

`validate_geometry` calls it last, and a volume means nothing for a body that
fails the checks before that. Call it directly to tell a cavity from a solid that
is inside out:

```rust
use geometry::{Frame, Point3, Vector3};
use numeric::Tolerance;
use test_bodies::{block, world};
use rcad_topology::GeometricError;

let t = Tolerance::default();
let mut body = block([10.0; 3], &world(), t)?.body;
let inside = Frame::new(
    Point3::new(3.0, 3.0, 3.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let mut cavity = block([4.0; 3], &inside, t)?.body;
cavity.invert()?;
body.copy_from_with_new_ids(&cavity)?;

let mut inward = Vec::new();
for (shell, _) in body.shells().iter() {
    if body.signed_shell_volume(shell)?.value() < 0.0 {
        inward.push(shell);
    }
}
assert_eq!(inward.len(), 1);
let found = body.validate_geometry(t);
assert!(matches!(
    found,
    Err(GeometricError::ShellInsideOut { shell, .. }) if shell == inward[0]
));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Body kind

A body is a solid or a sheet. `BodyKind::Solid` encloses a volume;
`BodyKind::Sheet` is a surface with no inside, with or without a boundary.
`Body::new` makes a solid, `body.kind()` reads the kind, and
`body.set_kind(kind)` changes it. `set_kind` checks nothing and cannot fail, so
a solid can be built face by face with its kind set first. No operator reads or
changes the kind. The kind is stated and the free halfedges are computed;
neither is worked out from the other.

`validate()` fails with `Fault::FreeEdgeOnSolid` on a solid with a free
halfedge. It names the edge of the first free halfedge in storage order, and
reports it before any winding fault. A sheet may have free halfedges or none.
`validate_structure()` never reads the kind. For a sheet, `Face::same_sense()`
says whether the surface normal points toward the front.

A record keeps the kind, and `from_record` loads it without checking it against
the free halfedges, so an open solid loads. In JSON a solid has no `"kind"` key,
and a record without one is a solid; a sheet has `"kind":"Sheet"`. Any other
string, a number or `null` is a `serde` error.

```rust
use geometry::{Frame, Line, Line2, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use std::sync::Arc;
use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, Entity, Fault, IdSource};

let t = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let side = geometry::ParameterRange::new(-10.0, 10.0)?;
let plane = Arc::new(Plane::new(frame, side, side, t)?);
let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry, geometry::GeometryError> {
    let length = (b - a).length();
    let pcurve = Arc::new(Line2::new(
        Point2::new(a.x, a.y),
        Vector2::new((b.x - a.x) / length, (b.y - a.y) / length),
        geometry::ParameterRange::new(0.0, length)?,
    )?);
    Ok(EdgeGeometry {
        curve: Arc::new(Line::between(a, b, t)?),
        along: pcurve.clone(),
        against: pcurve,
    })
};

// The two-sided square of "Building a body": two faces, four edges.
let corners = [
    Point3::new(0.0, 0.0, 0.0),
    Point3::new(1.0, 0.0, 0.0),
    Point3::new(1.0, 1.0, 0.0),
    Point3::new(0.0, 1.0, 0.0),
];
let mut body = Body::new(IdSource::new());
assert_eq!(body.kind(), BodyKind::Solid);
let outer = body.make_vertex_face_shell(corners[0], plane)?;
let first = body.make_edge_vertex(Corner::LoneVertex(outer), corners[1], edge(corners[0], corners[1])?)?;
let mut last = first;
for i in 1..3 {
    let twin = body.halfedges().get(last)?.twin();
    last = body.make_edge_vertex(Corner::Before(twin), corners[i + 1], edge(corners[i], corners[i + 1])?)?;
}
let twin = body.halfedges().get(last)?.twin();
let front = body.make_edge_face(Corner::Before(twin), Corner::Before(first), edge(corners[3], corners[0])?, None)?;
let back = body.halfedges().get(body.halfedges().get(front)?.twin())?.parent_loop();
let back = body.loops().get(back.ok_or("no face on that side")?)?.face();
body.set_face_sense(back, false)?;

// Closed, so it is valid as either kind.
assert!(body.validate(t).is_ok());
body.set_kind(BodyKind::Sheet);
assert!(body.validate(t).is_ok());

// Open it. As a sheet that is fine; as a solid it is a fault, on an edge of
// the boundary.
body.remove_face(back)?;
assert!(body.validate(t).is_ok());
body.set_kind(BodyKind::Solid);
assert!(body.validate_structure(t).is_ok());
let fault = body.validate(t).unwrap_err();
assert_eq!(fault.fault, Fault::FreeEdgeOnSolid);
assert!(matches!(fault.entity, Entity::Edge(_)));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Entity tolerance

A vertex or an edge can carry a linear tolerance of its own, in millimetres, for
a place where the geometry is looser than the session's. `vertex.tolerance()`
and `edge.tolerance()` give it as an `Option<f64>`: `None`, which every new
entity has, means the session's tolerance applies. `body.set_vertex_tolerance`
and `body.set_edge_tolerance` store a value or clear it with `None`. They
refuse, leaving the body as it was, a stale handle with
`TopologyError::StaleHandle`, and, checked second, a value that is not positive
and finite with `TopologyError::InvalidTolerance`. Zero, `-0.0`, a negative
number, NaN and infinity are refused; `5e-324` and `f64::MAX` are not. A value
is stored as given, even one below the session's: the body does not know the
session's tolerance, and a smaller value has no effect once it is combined with
it. An entity's value is its own: setting an edge's does not set its vertices',
and no operator changes a value it keeps. KEV, the inverse of MEV, removes the
end vertex with its value.

`Tolerance::with_linear_at_least(value)` combines the two: it returns the
tolerance with its linear value raised to `value` if that is larger, and the
tolerance itself, bit for bit, if `value` is equal or smaller. The angular value
is kept. It refuses a `value` that is not positive and finite, even one below
the tolerance, with `ToleranceError::NotPositiveFinite`. The result's linear
value is one of the two, so the order of several calls does not matter.

### Growth limit

A stored value may be at most `Tolerance::GROWTH_LIMIT` (10) times the session's
linear tolerance, which is `tolerance.max_entity_linear()`: the product rounded
to nearest in `f64`, and `+inf` if it overflows. A value `<=` the limit passes,
one equal to it too; above it, `validate()` and `validate_structure()` fail
with `Fault::ToleranceTooLoose` at the vertex or the edge. Every vertex is
checked in storage order, then every edge, and the first one that fails is
named. The check comes after the positions are known to be finite and before
coincidence, so a looser value never reaches the coincidence check.

The setters have no upper limit, because the body does not know the session's
tolerance. So loosening an entity can make a valid body invalid: validate it
again. Because the limit is the rounded `f64` product, with a session value of
`1e-6` it is `9.999999999999999e-6`, one step under the decimal `1e-5`, which is
therefore above it. With `1e-5` the limit is exactly the literal `1e-4`.

`validate()` compares vertices at the larger of their two effective tolerances
(see [Coincidence](#coincidence)): the session's, widened to the stored value
if that is larger. An operator that splits an entity copies the value to both
pieces, and one that merges two keeps the larger value, as
`split_edge_make_vertex` and `join_edges_kill_vertex` do for edges (see
[Splitting an edge](#splitting-an-edge)), and as `sew_edges` does for the
vertices it merges and the edge it keeps (see
[Sewing two free edges](#sewing-two-free-edges)). `cut_edge` copies the value
to the edge it makes and to the vertices it splits (see
[Cutting an edge](#cutting-an-edge)).

A record keeps the values. In JSON a vertex or an edge writes `"tolerance"` as
its last key, and leaves it out when `None`; a record without the key has
`None`. `from_record` refuses a value that is not positive and finite with
`LoadError::InvalidTolerance`, carrying the ID of the vertex or edge. It checks
before it builds the edge's curve, so a bad value with a bad curve reports the
value. A value above the growth limit of the tolerance passed to `from_record`
is refused later, by the validation that ends the load, as `LoadError::Invalid`
with `Fault::ToleranceTooLoose`. `VertexRecord` and `EdgeRecord` have the new
field `tolerance`, so a struct literal needs it.

```rust
use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use numeric::{Tolerance, ToleranceError};
use std::sync::Arc;
use rcad_topology::{Body, Corner, EdgeGeometry, IdSource, TopologyError};

let t = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    t,
)?;
let side = ParameterRange::new(-10.0, 10.0)?;
let plane = Arc::new(Plane::new(frame, side, side, t)?);
let pcurve = Arc::new(Line2::new(
    Point2::new(0.0, 0.0),
    Vector2::new(1.0, 0.0),
    ParameterRange::new(0.0, 1.0)?,
)?);
let edge = EdgeGeometry {
    curve: Arc::new(Line::between(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0), t)?),
    along: pcurve.clone(),
    against: pcurve,
};

// One edge and its two vertices.
let mut body = Body::new(IdSource::new());
let start = body.make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane)?;
let halfedge = body.make_edge_vertex(Corner::LoneVertex(start), Point3::new(1.0, 0.0, 0.0), edge)?;
let halfedge = body.halfedges().get(halfedge)?;
let (vertex, edge) = (halfedge.origin(), halfedge.edge());

// A new entity has none. A stored value is read back as it was set.
assert_eq!(body.vertices().get(vertex)?.tolerance(), None);
body.set_vertex_tolerance(vertex, Some(1e-4))?;
assert_eq!(body.vertices().get(vertex)?.tolerance(), Some(1e-4));
assert_eq!(body.edges().get(edge)?.tolerance(), None);

// Zero is refused, and the stored value stays.
assert_eq!(body.set_vertex_tolerance(vertex, Some(0.0)), Err(TopologyError::InvalidTolerance));
assert_eq!(body.vertices().get(vertex)?.tolerance(), Some(1e-4));
body.set_vertex_tolerance(vertex, None)?;
assert_eq!(body.vertices().get(vertex)?.tolerance(), None);

// The session's tolerance, widened to the stored value.
let wider = Tolerance::default().with_linear_at_least(1e-4)?;
assert_eq!(wider.linear(), 1e-4);
assert_eq!(wider.angular(), Tolerance::default().angular());
assert_eq!(Tolerance::default().with_linear_at_least(1e-6)?, Tolerance::default());
assert_eq!(
    Tolerance::default().with_linear_at_least(-1.0),
    Err(ToleranceError::NotPositiveFinite),
);

// The growth limit: 10 times the session's, here exactly 1e-4.
assert_eq!(Tolerance::GROWTH_LIMIT, 10.0);
assert_eq!(Tolerance::default().max_entity_linear(), 1e-4);
# Ok::<(), Box<dyn std::error::Error>>(())
```

A box with one vertex at the limit, then one step above it:

```rust
use numeric::Tolerance;
use test_bodies::{block, world};
use rcad_topology::{Entity, Fault};

let t = Tolerance::default();
let mut body = block([2.0, 3.0, 5.0], &world(), t)?.body;
let vertex = body.vertices().iter().map(|(h, _)| h).next().ok_or("no vertex")?;

// At the limit it passes.
body.set_vertex_tolerance(vertex, Some(t.max_entity_linear()))?;
assert!(body.validate(t).is_ok());

// One step above is refused, at that vertex. The setter did not mind.
body.set_vertex_tolerance(vertex, Some(t.max_entity_linear().next_up()))?;
let error = body.validate(t).unwrap_err();
assert_eq!(error.fault, Fault::ToleranceTooLoose);
assert_eq!(error.entity, Entity::Vertex(vertex));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Saving and loading

`body.record()` gives a `BodyRecord`: plain data, sorted by ID, with each
curve and surface as a record from the `records` crate. `Body::from_record(&record, ids,
tolerance)` rebuilds the body with the same IDs and checks its structure with
`validate_structure`, not its winding.

```rust
use rcad_topology::{Body, IdSource};
use numeric::Tolerance;

let body = Body::new(IdSource::new());
let record = body.record()?;
let loaded = Body::from_record(&record, IdSource::new(), Tolerance::default())?;
assert_eq!(loaded.record()?, record);
# Ok::<(), Box<dyn std::error::Error>>(())
```

A free halfedge has no loop and no p-curve in its record. A halfedge record
with one and not the other fails to load with `LoadError::LoopWithoutPcurve` or
`LoadError::PcurveWithoutLoop`.

The marker of a collapsed side (see [Checking a body](#checking-a-body)) is
saved with its halfedge, as `HalfEdgeRecord::collapsed_side`: a
`CollapsedSideRecord` with the path's p-curve and the `reversed` flag. A marker
on a free halfedge fails to load with `LoadError::PcurveWithoutLoop`. Whether it
fits its corner is not checked on loading; `validate_geometry` does that. In
JSON a halfedge without a marker has no `collapsed_side`, so files from before
markers load, and a body without markers is written as before. A marker in JSON
must have both `pcurve` and `reversed`.

With the `serde` feature, records serialize with serde. JSON is meant for
debugging and tests. Enable `serde_json`'s `float_roundtrip` feature, or
coordinates can come back one bit off. A free halfedge's loop and p-curve are
left out of JSON, so the JSON of a halfedge on a face is as before.

A record keeps what each shape's constructor takes, and loading goes back
through the constructor. Lines and frames normalize their directions there,
so one that is not along an axis can come back with its last bit changed,
and again on each reload. Compare such geometry within tolerance.

Only `Line`, `Circle`, `Ellipse`, `NurbsCurve`, `Line2`, `Circle2`, `Ellipse2`,
`NurbsCurve2`, `Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus` and `NurbsSurface`
have records. `records` recognises a shape by downcasting it through
`as_any()`, and a shape it does not know has none. A body that uses another
`Curve`, `Curve2` or `Surface` cannot be saved, and `record()` fails with
`TopologyError::NoGeometryRecord`.

A spline comes back bit for bit: its degree, knots, points and weights are
stored as given and rebuilt by the same constructor. `build` fails with a
`RecordError`, which wraps the `NurbsError` of a bad spline or the
`GeometryError` of a bad analytic shape.

```rust
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use records::{CurveRecord, RecordError};

let knots = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0])?;
let curve = NurbsCurve::new(
    knots,
    vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)],
    vec![1.0, 0.5],
)?;
let record = CurveRecord::of(&curve).expect("a NurbsCurve has a record");
let rebuilt = record.build(Tolerance::default())?;
let rebuilt = rebuilt.as_any().downcast_ref::<NurbsCurve>().unwrap();
assert_eq!(rebuilt.weights(), curve.weights());

// A weight of zero is refused when the record is built.
let CurveRecord::NurbsCurve { knots, control_points, .. } = record else { unreachable!() };
let bad = CurveRecord::NurbsCurve { knots, control_points, weights: vec![1.0, 0.0] };
assert!(matches!(bad.build(Tolerance::default()), Err(RecordError::Nurbs(_))));
# Ok::<(), Box<dyn std::error::Error>>(())
```

A surface is saved the same way. Its record holds the knots in `u` and in `v`,
and the points and weights in the order `NurbsSurface::new` takes, with `v`
fastest.

```rust
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsSurface};
use records::SurfaceRecord;

let surface = NurbsSurface::new(
    KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0])?,
    KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0])?,
    vec![
        Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0),
        Point3::new(3.0, 0.0, 0.0), Point3::new(3.0, 2.0, 1.0),
    ],
    vec![1.0, 1.0, 1.0, 0.5],
)?;
let record = SurfaceRecord::of(&surface).expect("a NurbsSurface has a record");
let rebuilt = record.build(Tolerance::default())?;
let rebuilt = rebuilt.as_any().downcast_ref::<NurbsSurface>().unwrap();
assert_eq!(rebuilt, &surface);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Change reports

An operation returns its body with a `Report<R>`, where `R` is the operation's
own enum of roles. The report has one entry for each face, edge and vertex of
the result (`Kept`, `Moved`, `Piece`, `Merged` or `Made`), and lists the operand
entities that are gone. `Report::check` proves it complete against `Inventory`
lists of the operands and the result, and `Report::join` makes one report of
two steps.

The `topology` crate this guide is tested from does not depend on `kernel`, so
this example is marked as text here and runs as a doctest of the `kernel`
crate, in its `//!` docs. `crates/kernel/tests/usage.rs` checks that the two
copies match.

```text
use rcad_kernel::{EntityRef, Entry, Fate, Inventory, Report};
use topology::StableId;

let face = |n| EntityRef::face(StableId::new(n).unwrap());
let inventory = |ids: &[u64]| {
    let mut inventory = Inventory::new();
    for &n in ids {
        inventory.insert(face(n));
    }
    inventory
};

// Step 1 cuts face 1 in two, and keeps face 2.
let mut first: Report<&str> = Report::new();
first.set(face(2), Entry::Kept);
first.set(face(3), Entry::Piece(face(1)));
first.set(face(4), Entry::Piece(face(1)));
first.check(&[inventory(&[1, 2])], &inventory(&[2, 3, 4]), 0)?;

// Step 2 drops face 4 and adds a cap.
let mut second: Report<&str> = Report::new();
second.set(face(2), Entry::Kept);
second.set(face(3), Entry::Kept);
second.set(
    face(5),
    Entry::Made { role: "cap", from: Default::default(), request: Default::default() },
);
second.mark_removed(face(4));
second.check(&[inventory(&[2, 3, 4])], &inventory(&[2, 3, 5]), 0)?;

// One report from the original operand to the last result.
let both = Report::join(&first, &second)?;
both.check(&[inventory(&[1, 2])], &inventory(&[2, 3, 5]), 0)?;
assert_eq!(both.entry(face(3)), Some(&Entry::Piece(face(1))));
assert_eq!(both.fates()[&face(1)], [Fate::InPieces].into());
```

### Parent records

Each entity of a body may name the entities it came from, its parents, by
stable ID. They are history: a parent need not exist any more.
`Body::set_parents(entity, &ids)` replaces the list, an empty one clears it, and
`Body::parents(entity)` reads it. The list is kept as given: in its order, with
an ID named twice still there twice, and of any length. `validate_structure`
and `validate`, and so loading, read it only to refuse an entity that names
itself, with `Fault::SelfParent`.

```rust
use rcad_topology::{Body, Entity, IdSource, StableId};
use geometry::{Frame, ParameterRange, Plane, Point3, Vector3};
use numeric::Tolerance;
use std::sync::Arc;

let tolerance = Tolerance::default();
let origin = Point3::new(0.0, 0.0, 0.0);
let frame = Frame::new(origin, Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0), tolerance)?;
let side = ParameterRange::new(-1.0, 1.0)?;
let mut body = Body::new(IdSource::new());
body.make_vertex_face_shell(origin, Arc::new(Plane::new(frame, side, side, tolerance)?))?;
let (handle, _) = body.vertices().iter().next().ok_or("no vertex")?;
let vertex = Entity::Vertex(handle);

let parents = [StableId::new(900).ok_or("zero")?, StableId::new(901).ok_or("zero")?];
body.set_parents(vertex, &parents)?;
assert_eq!(body.parents(vertex)?, parents);
let loaded = Body::from_record(&body.record()?, IdSource::new(), tolerance)?;
assert_eq!(loaded.record()?, body.record()?);
# Ok::<(), Box<dyn std::error::Error>>(())
```

In JSON a body without parents has no `"parents"` key, so it is written as
before and a file from before parents loads with none. With them, the body has
one more key, after `shells`, with an entry for each entity that has any, in
order of the entity's ID:

```json
"parents": [
  { "id": 1, "parents": [900, 901] }
]
```

Loading refuses two entries for one `id` (`LoadError::DuplicateId`), an `id`
that no entity of the body has (`LoadError::UnknownId`), and an entity that
names itself (`LoadError::Invalid`). An empty list, or an empty `"parents"`,
is accepted and not written back. The JSON has no version number: a key that
may be absent has a default and is left out when it holds it, as this one is.
An older build ignores the key, and drops the history without saying so.

What each operator of `Body` does to the lists. No operator of `Body` writes a
list of its own: the caller that knows where an entity came from does, as the
split steps of the boolean in `kernel` do for the pieces of an edge or a face.
A piece names the entity that was split, not that entity's parents.

| Operator | Lists |
|---|---|
| `invert`, `transform` | All kept. |
| `split_edge_make_vertex` | The old edge's and its halfedges' go; the vertex and the halves have none. |
| `join_edges_kill_vertex` | Those of the two edges, their halfedges and the vertex go; the new edge has none. |
| `sew_edges` | Those of the two halfedges, the edge of `gone` and any merged vertex or shell go; the rest are kept. |
| `cut_edge` | All kept; the new edge, halfedges, vertices and shell have none. |
| `make_vertex_face_shell`, `make_edge_vertex`, `make_edge_face`, `cap_boundary` | All kept; what is made has none. |
| `kill_vertex_face_shell`, `kill_edge_vertex`, `kill_edge_face`, `remove_face` | Those of what is removed go. |
| `kill_edge_make_hole`, `make_edge_kill_hole` | Those of what is removed go; the new loop or edge has none. |
| `kill_face_make_handle` | The face's goes; the loop keeps its own. |
| `make_face_kill_handle` | All kept; the new face has none. |
| `remove_faces` | Those of what is removed go; a new shell has none. |
| `renew_id` | The entity keeps its list under the new ID. |
| `duplicate`, `copy_from` | Copied as they are. |
| `copy_from_with_new_ids` | Parents that were in the copied body take their new IDs; the others are dropped. |

An operation that fails leaves every list as it was.

## Extruded bodies

`extrude_solid(profile, vector, tolerance, ids)` pushes a `Profile` (see
[Planar profiles](#planar-profiles)) along a vector, whose length counts, and
gives a solid. `extrude_sheet` takes the same and gives the sides without the
caps, open at both ends. Both are in `kernel` and return a `LayeredBody`: the
body and its report.

The vector may point to either side of the profile's plane, and at an angle to
it. The start cap is always the one on the profile's plane, and every normal,
with its face's sense, points out. On a sheet, whose front is what the sense
gives, that is the side that would be outside the solid.

Each hole of the profile is a tunnel through the solid, from cap to cap, and its
walls face into the tunnel. The sheet of a profile with holes is one body with an
open shell for each loop: the outer one first, and then the holes in their order.

Each edge of the profile sweeps one side. A line gives a `Plane`, a
circle or an arc pushed along its axis a `Cylinder`, and anything else a
`NurbsSurface`. An arc pushed at an angle to its axis has splines for its two
edges as well, since a spline side does not have the angle as its parameter. So
does one whose `Cylinder` would be off by the linear tolerance or more because
the vector is not quite along the axis. With the default tolerance that takes a
push of more than 1 km, and above about 1.049 km such a push is refused, as for
any spline side.

In the report, a side, a ring edge, an upright and a vertex each carry the
position of their edge in `profile.outer().edges()`. That is the order after the
profile has turned a clockwise loop round and cut splines at their creases;
`profile.outer().sources()` gives the caller's curve for each. The edges of the
holes are counted on after those, hole by hole in the order of
`profile.holes()`. If the outer loop has four edges, the first edge of the first
hole is number 4.

An `ExtrudeError` is one of:

- `Construct`: the vector has no direction, is at less than the angular tolerance
  to the profile's plane (`DirectionInProfilePlane`), or leaves the caps less
  than the linear tolerance apart (`ExtentBelowTolerance`). A height equal to
  the tolerance is accepted;
- `Side`: the surface of one side was refused, with the position of its edge,
  counted as in the report. A side that is a spline cannot be longer than
  `nurbs::MAX_KNOT`, 2^20 mm or about 1.049 km. A curved side, a circle's
  included, is refused with `DirectionInProfilePlane` if the push is at so low
  an angle to the plane that the curve's control points, seen along it, are all
  less than the linear tolerance from the line through the first control point
  and the one farthest from it. So is a straight spline pushed almost along
  itself, when its control points, seen along the push, are all that close to
  the first one. A side made from a `Line` has no such limit;
- `Layered`: the faces could not be put together;
- `Invalid`: the finished body failed `validate_geometry`, which every extrusion
  runs. A profile made with a looser tolerance than the one given here can do
  that.

`Holes` is no longer returned. It was for a profile with holes, before they were
built.

A profile that crosses itself is not found. Nor, in general, is a hole that meets
the outer loop or another hole, or that is not inside the outer loop.

```text
use construct::{Profile, ProfileCurve};
use geometry::{GeometryError, Line, Point3, Vector3};
use rcad_kernel::{Entry, LayeredRole, extrude_solid};
use numeric::Tolerance;
use std::collections::BTreeSet;
use topology::{IdSource, MeasureOptions};

let tolerance = Tolerance::default();
let rectangle = |low: [f64; 2], high: [f64; 2]| -> Result<Vec<_>, GeometryError> {
    let corners = [low, [high[0], low[1]], high, [low[0], high[1]]];
    let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
    let edge = |i: usize| Line::between(corners[i], corners[(i + 1) % 4], tolerance);
    (0..4).map(|i| edge(i).map(ProfileCurve::Line)).collect()
};
// 4 by 3 mm, with a hole of 1 by 1 mm.
let outline = rectangle([0.0, 0.0], [4.0, 3.0])?;
let hole = rectangle([1.0, 1.0], [2.0, 2.0])?;
let profile = Profile::new(outline, vec![hole], tolerance.angular(), tolerance)?;

// Down and to one side. The volume is the area, 11 mm², times the height, 5 mm.
let vector = Vector3::new(1.0, 0.0, -5.0);
let made = extrude_solid(&profile, vector, tolerance, IdSource::new())?;
let volume = made.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 55.0).abs() < 1e-9);

// The report has a side for each edge of the profile: four of the outline, and
// then the four walls of the tunnel.
let mut sides = BTreeSet::<usize>::new();
for (_, entry) in made.report().entries() {
    if let Entry::Made { role: LayeredRole::Side { .. }, request, .. } = entry {
        sides.extend(request);
    }
}
assert!(sides.into_iter().eq(0..8));
```

## Revolved bodies

`revolve_solid(profile, axis_origin, axis_direction, angle, tolerance, ids)` turns
a `Profile` (see [Planar profiles](#planar-profiles)) about an axis in its plane
and gives a solid, as a `LayeredBody`. The angle is in radians, and the turn is
anticlockwise seen against the axis's direction. For the other way, reverse the
direction. For a full turn, pass exactly `TAU`.

The profile is made of lines along the axis, which sweep a `Cylinder`, lines
square to it, which sweep a `Plane`, and slanted lines, which sweep a `Cone`. An arc
about a centre on the axis sweeps a `Sphere`, and any other arc a `Torus`. It can also
have splines, which sweep a `NurbsSurface`. Any of them can be next to any other. Holes
are errors for now. An arc that would make a torus reaching its own axis is an error too,
but given as a spline it is not.

A part turn has two caps: one on the profile's plane, and one on that plane turned by
the angle. Each corner of the profile goes round on a `Circle` whose parameter is the
angle, or on a spline between a spline side and another or a plane (below). A full
turn has no caps. Its sides have their seam where the profile was, but for its planes,
which have none. A corner at the end of a spline goes round on a spline as well, unless it
meets an arc, a line along the axis or a slanted one.
That spline's parameter is the `u` of the side's surface and not the angle, so every
p-curve on both of its sides is exact.

Where a spline meets an arc, a line along the axis or a slanted one, the corner stays on
a `Circle`, and the side of the arc or line stays exact. The p-curve of the circle on the
spline side is fitted, at the angle, with a knot where the arcs of the circle's spline
meet. The fit aims at a hundredth of the linear tolerance, or at 4 times the gap between
the spline and the other edge if that is more. If that would take too long, which it does
on a radius very large against the tolerance, it may use up to 10 times the tolerance. If
its bound on the distance is the linear tolerance or more, the edge stores it (the next
`f64` above the bound).

A full turn of a profile that is clear of the axis is a ring, which has a hole
through it. A rectangle makes a washer, with two flat faces and two walls. A whole circle
makes one face, a whole `Torus`, with two seams. A closed
spline makes one face with two seams: the spline itself, and the circle where it
closes, which is a spline as well. It may have a corner where it closes, but not
elsewhere: `Profile::new` cuts a spline at its creases, and each piece then makes its
own face. Far from the origin, rounding alone can look like a crease at the angular
tolerance. A larger `crease_angle`, such as `1e-6`, keeps the spline whole.

An edge of the profile is on the axis if both its ends are less than the linear
tolerance from it. It sweeps nothing. The caps of a part turn share it. After a
full turn it is gone, and a plane that reaches the axis is a disc with one edge.
The profile need not be exact there: the solid has such an edge on the axis itself.

A cone that reaches the axis has its apex there, with a pole as described below for a
spline. An end of its line less than the linear tolerance from the axis goes on to it.
The same goes for a sphere and its arc: half a circle about a centre on the axis makes a
ball with one face, one edge and two poles.

Where a spline side reaches the axis next to such an edge it has a pole: one vertex,
with a `CollapsedSideMarker` on the face for the side of its (u, v) that is that point.
Half a circle given as a spline makes a ball with one face, one edge and two poles. An
end less than the linear tolerance from the axis goes on to the axis itself, and with
it the control points next to it that are as near, of which there can be at most one
fewer than the spline's degree. If the spline ends farther off than that, there is no
pole, also when the next edge starts on the axis across a gap. All other control points
have to stay the tolerance or more away, so a side cannot touch the axis at its middle.
A part turn can also meet the axis at a single corner of a spline, with no edge along the
axis: the two caps share that vertex. A full turn of such a profile is an error.

The report has the same roles and positions as an extrusion's, with the circles as
its uprights. What the two ends of a turn share is in ring 0, and so are the seams
and the vertices of a full turn.

A `RevolveError` is one of:

- `Holes`: the profile has holes;
- `UnsupportedSide`: the side of an edge is not built yet, with its position. That is
  a line within the angular tolerance of along or square to the axis that is too long to
  be taken as exactly so, an arc as far as that out of the profile's plane, or an arc
  of a sphere with an end past the axis that is out of the plane and clear of the axis;
- `Construct`: the axis has no direction, the angle is not above 0 or is over a
  full turn, or the profile is not in a plane that holds the axis or reaches
  across it. For a spline its control points are what counts, and for an arc the points
  where it is nearest to the axis and farthest from it;
- `CapsTooClose`: a corner off the axis ends up less than the linear tolerance
  from where it started, with its position and the distance. A very small turn
  does that, and so does one just short of a full turn;
- `TouchesAxis`: a full turn of a profile with a corner on the axis and no edge
  along it there, with its position. The solid would meet itself at that point;
- `Cavity`: a full turn of a profile with edges on the axis that do not follow one
  another. What is between them would be a cavity inside the solid. It has the
  position of the edge that leaves the axis the second time;
- `Side`: the surface of one side was refused, with the position of its edge. A
  line along the axis with only one end less than the linear tolerance from it
  gives `Geometry(ExtentBelowTolerance)` here, with the distance of that end. An
  edge on the axis whose ends are less than the tolerance apart along it gives
  that error with that length. So does a line along the axis and clear of it that
  is itself shorter than the tolerance; only a line made with a finer tolerance
  is that short. A spline gives it for a control point less than the tolerance from
  the axis that does not go on to it with an end, with that distance. An arc that is not
  about a centre on the axis and gets that near it, or to that distance, gives
  `Geometry(TorusReachesAxis)`, and so does one whose centre is past the axis by that
  distance or more, such as a barrel's side: give it as a spline. A p-curve next to a
  side with the angle that cannot be brought within 10 times the linear tolerance gives
  `Fit` here, with the spline's position;
- `Layered` and `Invalid`, as for an extrusion.

`ClearOfAxis` is no longer returned. It was for a full turn of a profile clear of
the axis, before rings were built.

A profile that crosses itself is not found.

```text
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Frame, GeometryError, Line, ParameterRange, Point3, Vector3};
use rcad_kernel::revolve_solid;
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use topology::{IdSource, MeasureOptions};

let tolerance = Tolerance::default();
// 2 mm high, and from `near` to 3 mm away from the y axis.
let rectangle = |near: f64| -> Result<Vec<ProfileCurve>, GeometryError> {
    let corners = [(near, 0.0), (3.0, 0.0), (3.0, 2.0), (near, 2.0)];
    let corners = corners.map(|(x, y)| Point3::new(x, y, 0.0));
    let edge = |i: usize| Line::between(corners[i], corners[(i + 1) % 4], tolerance);
    (0..4).map(|i| edge(i).map(ProfileCurve::Line)).collect()
};
let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vector3::new(0.0, 1.0, 0.0));

// A quarter turn about the y axis. By Pappus's theorem the volume is the area,
// 4 mm², times the way of its centre, which is 2 mm from the axis.
let profile = Profile::new(rectangle(1.0)?, vec![], tolerance.angular(), tolerance)?;
let made = revolve_solid(&profile, origin, up, FRAC_PI_2, tolerance, IdSource::new())?;
let volume = made.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 4.0 * PI).abs() < 1e-9);

// All the way round it makes a ring: two flat faces and two walls.
let made = revolve_solid(&profile, origin, up, TAU, tolerance, IdSource::new())?;
let volume = made.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 16.0 * PI).abs() < 1e-9);
assert_eq!(made.body().faces().len(), 4);

// With an edge on the axis it makes a cylinder.
let profile = Profile::new(rectangle(0.0)?, vec![], tolerance.angular(), tolerance)?;
let made = revolve_solid(&profile, origin, up, TAU, tolerance, IdSource::new())?;
let volume = made.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 18.0 * PI).abs() < 1e-9);
assert_eq!(made.body().faces().len(), 3);

// Half a circle of radius 3 as a spline, with its ends on the axis, makes a ball. It
// has one face, a pole at each end and the seam between them.
let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
let half_turn = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2)?;
let half = Circle::new(Frame::new(origin, z, x, tolerance)?, 3.0, half_turn, tolerance)?;
let half = ProfileCurve::Spline(NurbsCurve::from_circle(&half)?);
let ends = [3.0, -3.0].map(|y| Point3::new(0.0, y, 0.0));
let back = Line::between(ends[0], ends[1], tolerance)?;
let edges = vec![half, ProfileCurve::Line(back)];
let profile = Profile::new(edges, vec![], tolerance.angular(), tolerance)?;
let made = revolve_solid(&profile, origin, up, TAU, tolerance, IdSource::new())?;
let volume = made.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 36.0 * PI).abs() < 1e-9);
assert_eq!([made.body().vertices().len(), made.body().edges().len()], [2, 1]);
```

## Lofted bodies

`loft_solid(&sections, options, tolerance, ids)` goes through a row of sections,
from the first to the last, and gives a solid with a flat cap at each end, as a
`LayeredBody`. `loft_sheet` takes the same and leaves out the caps, so its front
is the outside of the solid.

A section is a `LoftSection`, as in [Sharp sections](#sharp-sections): a closed row
of spline curves, one per segment. `NurbsCurve::from_line` and `from_circle` make
them. All sections have the same number of segments; `split_sections_at` cuts ones
that do not at matching points. A section that is one closed curve, such as a full
circle, gives one side with a seam.

`LoftBodyOptions` has two parts:

- `fit` is the `LoftOptions` of the surfaces. By default they are smooth across the
  sections. `LoftBodyOptions::ruled()` goes straight from each section to the next.
  It is short for degree 1;
- `line_up` is what [lining up](#lining-up-sections) may do to the sections first.
  By default it may turn a later section round or move its start, never the
  first one. Call `line_up_sections` yourself to see what it does. A closed curve
  with a corner where it starts keeps that start, so its side twists by as much
  as the starts differ.

A smooth loft has one layer of sides, however many sections it goes through, and
only its end sections have edges. A ruled loft has a layer for each pair of
neighbours, since each section between is a crease. So has a section between the
ends that is marked `.sharp()`: it ends one layer and starts the next, and each is
fitted on its own, smooth inside and creased at the sharp section, which has edges.
A degree that is given has to fit the shortest layer. Every side is a
`NurbsSurface`. An edge between two sides is taken from one of them, and
`validate_geometry` confirms the other. The report has the same roles as an
extrusion's, with the segments of the first section that is not a point as the
positions.

The first section or the last, or both, may be a `LoftSection::point`, as the apex of
a cone or a pyramid. Its end has one vertex, no edges and no cap, and every side that
reaches it has a collapsed-side marker there, so a circle and a point give the cone's
2 vertices, 2 edges and 2 faces. The report names the vertex as `RingVertex` of that
ring, 0 or the last, made for every position of the segments, and has no `RingEdge`
for that ring. A point between sections is refused. With a point at each end, a smooth
loft that has no sharp section between them has one layer, and neither end of it has
edges: its sides run from one vertex to the other, so a circle between two points gives
2 vertices, 1 edge and 1 face. A ruled one, or one with a sharp section, has the ring of
that section. A point is no part of lining up or of making the segments compatible, so
a `Construct` error from either, such as `SegmentCount` or `UnequalEndWeights`, counts
the curve sections only: after a point at the first section, section `k` of the error is
section `k + 1` of the row. The other errors name the section as it was given:
`SectionsTooClose`, `ShortSegment` and `Cap`.

It does not matter which way round the sections go, or which end comes first: the
normals always point out. A point may be on either side of the base.

A `LoftError` is one of:

- `SharpSection`: the first or the last section is marked sharp, so there is nothing
  to split on one side. `PointSection`: a section between the ends is a point;
- `ShortSegment`: every control point of a segment is less than the linear tolerance
  from its first;
- `Construct`: the sections cannot be lined up or fitted, for example because they
  have different numbers of segments or are too close together;
- `OpenSections`: the sections are not closed;
- `EndsCoincide`: the first and the last section are the same, which would make a
  closed ring;
- `CornersMeet`: a corner moves less than the linear tolerance from one end of a
  layer to the other;
- `Crease`: a side has a crease inside it, of the angular tolerance or more. See
  below;
- `Cap`: an end section is out of its plane by a tenth of the linear tolerance or
  more, or bounds no area. Only for a solid: the end sections of a sheet, and any
  section between, need not be flat, and a point has no cap;
- `CrossesCap`: a side of a solid passes through the flat cap on an end section,
  as beside two nearly coincident sections: it goes from more than the linear
  tolerance on one side of the cap's plane to more than that on the other, all
  the while more than the tolerance inside the cap's outline. A side that, where
  it passes through the plane, is outside the outline or no more than the
  tolerance inside it is built, and so is one that comes to the plane and goes
  back. Between the two, where the side is that far to one side of the plane only
  outside the outline or near it, either can happen;
- `CapUndecided`: whether a side passes through a cap was not decided within the
  work allowed. Straight outlines are not affected. It takes a curved outline
  that is very large next to the tolerance: with the default tolerance, a circle
  of radius 10 000 whose side passes through the plane right at the rim;
- `NoInside`: the volume is less than the area of the sides times the linear
  tolerance, as when all sections are in one plane;
- `Layered` and `Invalid`, as for an extrusion.

Apart from the caps, a loft that crosses itself or folds back is not found.

A side is one face, so it may not have a crease inside. What to do about a `Crease`
depends on where it comes from:

- **A section has a crease itself.** Make it a place where two segments meet.
- **The sections pass a smooth joint inside a segment at different speeds,** such as
  the joint of two curves in one spline. Cut all sections there with
  `split_sections_at`.
- **Whole circles in a smooth loft of three or more sections.** A circle's knots and
  weights must be at the same places as its neighbours'. They are, until lining up
  moves a start by other than whole quarters of a turn. It does so if the circles
  start in different directions, and also if their planes are tilted to each other,
  as along a bent tube. Give the frames of the circles x axes that match, and take
  the sections as they are given:
  `LoftBodyOptions::default().with_line_up(LineUpOptions::default().with_as_given(true))`.
  The sides then twist by as much as the starts differ. `ruled()` needs none of
  this.
- **A circle between other curves in such a loft.** Cut all sections at the circle's
  quarters.

A cut works only if each section has the same weight at its start and at all its
cuts. That is so if all its weights are equal, and for a circle at its own quarters.
A circle cut anywhere else is refused with `UnequalEndWeights`.

Taking the sections as given also helps where lining up refuses them. A tube cut off
at a slant of 45 degrees or more, with its start at the tip of the cut, can be
`AmbiguousStart`, since two points of the cut are equally near.

```text
use construct::LoftSection;
use geometry::{Line, Point3};
use rcad_kernel::{LoftBodyOptions, loft_solid};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use topology::{IdSource, MeasureOptions};

let tolerance = Tolerance::default();
// A square of 2 `half` by 2 `half`, `z` up: one segment for each side.
let square = |half: f64, z: f64| -> Result<LoftSection, Box<dyn std::error::Error>> {
    let corners = [(-half, -half), (half, -half), (half, half), (-half, half)];
    let corners = corners.map(|(x, y)| Point3::new(x, y, z));
    let mut segments = Vec::new();
    for i in 0..4 {
        let side = Line::between(corners[i], corners[(i + 1) % 4], tolerance)?;
        segments.push(NurbsCurve::from_line(&side)?);
    }
    Ok(LoftSection::curves(segments))
};
let sections = [square(1.0, 0.0)?, square(2.0, 3.0)?, square(1.0, 6.0)?];

// Straight between the sections: two frustums of 28 mm³, with a crease where they
// meet. There are four sides to each, and two caps.
let options = LoftBodyOptions::ruled();
let ruled = loft_solid(&sections, options, tolerance, IdSource::new())?;
assert_eq!(ruled.body().faces().len(), 10);
let volume = ruled.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 56.0).abs() < 1e-9);

// Smooth across the middle section, it has one side for each segment and bulges.
let options = LoftBodyOptions::default();
let smooth = loft_solid(&sections, options, tolerance, IdSource::new())?;
assert_eq!(smooth.body().faces().len(), 6);
let volume = smooth.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 68.8).abs() < 1e-9);

// A section between the ends can be marked sharp: each side of the smooth loft
// is then two, one in each layer, and the volume is the ruled loft's again.
let marked = [sections[0].clone(), sections[1].clone().sharp(), sections[2].clone()];
let options = LoftBodyOptions::default();
let sharp = loft_solid(&marked, options, tolerance, IdSource::new())?;
assert_eq!(sharp.body().faces().len(), 10);
let volume = sharp.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 56.0).abs() < 1e-9);

// The last section can be a point. The first square and a point 3 mm above its
// middle make a pyramid of 4 mm³, with a side for each segment and the base.
let apex = LoftSection::point(Point3::new(0.0, 0.0, 3.0));
let pyramid = [sections[0].clone(), apex];
let options = LoftBodyOptions::default();
let pyramid = loft_solid(&pyramid, options, tolerance, IdSource::new())?;
assert_eq!(pyramid.body().faces().len(), 5);
let volume = pyramid.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 4.0).abs() < 1e-9);

// The first section can be a point too, and both ends can be. The first square
// between two points, 3 mm above and below it, makes two pyramids of four sides
// each, and no cap at all.
let [above, below] = [3.0, -3.0].map(|z| LoftSection::point(Point3::new(0.0, 0.0, z)));
let double = [above, sections[0].clone(), below];
let options = LoftBodyOptions::ruled();
let double = loft_solid(&double, options, tolerance, IdSource::new())?;
assert_eq!(double.body().faces().len(), 8);
let volume = double.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 8.0).abs() < 1e-9);
```

## Swept bodies

`sweep_solid(&profile, path, options, tolerance, ids)` carries a `Profile`, with
any holes, along a path, and gives a solid with a flat cap at each end, as a
`LayeredBody`. `sweep_sheet` takes the same and leaves out the caps, so its front
is the outside of the solid. The path is any open smooth `Curve`.

`SweepBodyOptions::new(rule, limits)` takes the `FrameRule` that carries the
profile, as in [Frames along a path](#frames-along-a-path), and the
`SweepLimits` of [Swept surfaces](#swept-surfaces). The profile is **in place** by
default: it is where it is drawn, at the start of the path, and keeps its place in
the path's frames from there. With `.with_placement(SweepPlacement::InFrame)` its
coordinates are those of the frame at the start: the origin on the path, `x` and
`y` the frame's axes and `z` the tangent.

The profile must be square to the path at its start, within the linear tolerance.
The path may run through it or beside it, and the profile may lie ahead of the
start or behind it. Through its centroid, the volume is the area times the length
of the path.

Every side is a `NurbsSurface`, fitted to the limits' tolerance, also along a
straight path or a circle. The edges are taken from those surfaces, so the error
of the fit opens no gap. All loops of the profile are fitted at one row of
sections (`sweep_loops`), so a wall thinner than the tolerance does not come out
crossed. The report has the same roles as an extrusion's.

A spiral given as one curve takes sections in proportion to its turns, and time
that grows with their square. A tolerance much coarser than the profile can leave
a solid inside out, which is `Invalid`; a sheet has no inside and is built.

A `SweepError` is one of:

- `ClosedPath`: the path's ends are less than the linear tolerance apart;
- `NotSquare`: the profile leans to the path at its start;
- `Construct`: the path has a corner or stops and turns back
  (`Frame(FrameError::Crease)`), the rule gives no frame, the profile would fold
  over itself where the path curves tightly (`SweepFolds`), the tolerance was not
  met (`SweepToleranceNotMet`), or a spline of the profile has unequal end
  weights;
- `CornersMeet`: a corner ends where it started;
- `Layered` and `Invalid`, as for an extrusion.

A body that meets itself away from a bend is not found: a path that comes back
beside itself closer than the profile is wide, or a profile that crosses itself.
The fold test looks only where the fit's error is measured, so a profile that
passes the centre of curvature by a little between those places is not found.

```text
use construct::{FrameRule, Profile, ProfileCurve, SweepLimits};
use fit::FitTolerance;
use geometry::{Circle, Frame, GeometryError, ParameterRange, Point3, Vector3};
use rcad_kernel::{SweepBodyOptions, SweepPlacement, sweep_solid};
use numeric::Tolerance;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use topology::{IdSource, MeasureOptions};

let tolerance = Tolerance::default();
let frame = Frame::new(
    Point3::new(0.0, 0.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(1.0, 0.0, 0.0),
    tolerance,
)?;
// A pipe, drawn about the origin: 2 mm across with a bore of 1 mm.
let ring = |radius: f64| -> Result<Vec<ProfileCurve>, GeometryError> {
    let turn = ParameterRange::new(0.0, TAU)?;
    let circle = Circle::new(frame, radius, turn, tolerance)?;
    Ok(vec![ProfileCurve::Circle(circle)])
};
let profile = Profile::new(ring(1.0)?, vec![ring(0.5)?], tolerance.angular(), tolerance)?;

// Along a quarter of a circle of radius 10, on the frame at its start.
let path = Circle::new(frame, 10.0, ParameterRange::new(0.0, FRAC_PI_2)?, tolerance)?;
let rule = FrameRule::RotationMinimising { start: Vector3::new(0.0, 0.0, 1.0) };
let limits = SweepLimits::new(FitTolerance::new(1e-4)?);
let options = SweepBodyOptions::new(rule, limits).with_placement(SweepPlacement::InFrame);
let pipe = sweep_solid(&profile, &path, options, tolerance, IdSource::new())?;

// By Pappus and Guldin the volume is the area times the length of the path, here
// within the sweep's tolerance times the area of the surface.
let volume = pipe.body().volume(&MeasureOptions::default().with_error(1e-4))?;
assert!((volume.value() - 0.75 * PI * 10.0 * FRAC_PI_2).abs() < 0.05);
// Two caps, the outside and the bore.
assert_eq!(pipe.body().faces().len(), 4);
```

## Booleans

**Not supported yet**, each a typed error: an edge along which the two bodies
cross while it lies in a face,
except as said below, a curved edge that lies in a
cylinder's wall or along an edge of the other body (circles are answered in the
cases said below), tangent contact other than that
said below, equal
cylinders that cross, a sheet, a cavity in an operand or in the result, and any
face that is on neither a plane nor a cylinder, even one far from the other
body. Nor is an edge on a curve type of the caller's own: a call with one may
be refused. A later version may give a body for the same call.

A plane and a round wall, or two round walls with parallel axes, may touch along
a line: a drum that lies on a plate, drums side by side at two heights, a drum
inside a drum, a pin in a wider hole. They touch if they are strictly closer
than the tolerance at both ends of the heights that they share, and a wall in a
wall does not cut the tolerance or more into it elsewhere. Then neither face is
parted there: a union whose two faces are both kept is
`BooleanFault::NonManifoldResult`, and an intersection has nothing of the line.

The line may be inside both faces, or on or near a straight seam or edge: a drum
that rests on its seam, drums whose seams face each other, an edge of a box that
the line passes beside. "Near" is where the two surfaces are within the
tolerance of each other, about `sqrt(2 r T)` to each side for a wall of radius
`r` on a plane at a tolerance `T`: 0.06 mm for a radius of 2 mm at 2^-10 mm.
Such a seam or edge stands for the line: a rim or an edge is cut where it meets
it, up to that far from the exact line. Without one, a rim or an edge that
reaches the line from inside the other face is cut in two at the line.

The call is still `BooleanFault::TangentContact` where another edge or a corner
comes near the line, where the line ends on the rim or edge of both with no seam
or edge along it, where an arc leaves a point of the line, where two faces cross
at that seam or edge, or where a wall leans against the other far for its radius.
Where two seams near one line are apart but within 100 tolerances of each other,
it is that or `GuardBandViolation`. Where no vertex or edge says that there is a
touch, the call can be `BooleanFault::Unsolved` instead.

Two faces cross at a seam or edge that stands for the line where a round end is
centred on a box edge, where a drum's axis is up to the width of the band past a
side, and at any ridge within the band. A call that the lines would refuse as a
touch is run again without them, and a body, `NonManifoldResult` or
`VoidResult` that this gives is the answer: so no call is refused that was
answered before seams and edges stood for lines.

Flat faces of the two may lie on one another, with one body on each side, as
where one box stands on another, or both on one side, as where two boxes are
flush. Two faces are on one plane if, wherever one is over the other, they are
strictly closer than the tolerance. Two such planes that meet at an edge can
each be that close while the two bodies' edges or corners there are the
tolerance or more apart, and the call can then be refused, as
`BooleanFault::Unsolved`, `AmbiguousVertices` or `GuardBandViolation`. So can
bodies whose overlap is under about 32 tolerances wide. What the two share of
the plane is one region:

- With one body on each side, a union drops it and joins the bodies there, and
  an intersection has nothing of it.
- With both on one side, a union and an intersection keep the first body's copy,
  and a subtraction drops it. The region is a face of its own, with a new ID and
  both faces as parents, reported as `Merged`.

A circle or ellipse edge may lie in a flat face, as the rim of a drum that
stands on a box, of a hole that starts at a face, or of an oblique cut.

Circle edges of the two may run along one another, as where a drum stands on a
drum of its own radius, or a ring on a ring with one bore. The two whole
circles must be one: the distance of their centres, the difference of their
radii and what their tilt adds are together strictly under the tolerance. The
stretch they share is one edge of the result, reported as `Merged`. Their
walls must leave that edge in opposite directions, or be walls that are on one
another, as below. Two drums that are flush at an end with one of them tilted
by so much that the walls are not one are refused, although the walls part
further along.

Round walls may lie on one another. With one solid on each side: a plug in a
hole, flush with its ends, short of them or proud of them, a collar on a shaft,
a groove filled again. With both on one side: drums or rings that overlap,
drums flush at an end, a drum and its copy. The two walls must be one cylinder: over the heights that
both have, the difference of their radii and the distance of their axes are
together strictly under the tolerance. With one solid on each side, a union
drops what they share and joins the bodies there, an intersection has nothing of
it, and a subtraction keeps the target's wall. With both on one side, a union
and an intersection keep the first body's wall, reported as `Merged`, and a
subtraction drops it.

A seam of the second body inside a wall of the first is not drawn. What of it is
outside that wall is a `Piece` of it, and the report says nothing of the rest;
it is `Removed` only if all of it is inside. Its ends stay as vertices on the
rims. So IDs, and in some calls the counts of vertices and edges, depend on the
order of the operands: a drum and a turned copy of it make a drum with 4
vertices, 5 edges and 3 faces, not 2, 3 and 3.

A subtraction leaves no mark of the tool on the target's faces, but
vertices where the tool's rims and seam meet the target's edges: a plate less a
plug that sits inside its hole keeps its 7 faces and their IDs, with 12
vertices and 17 edges where it had 10 and 15. A union whose walls shut a hollow
in is `BooleanFault::VoidResult`, as where a plug stops above the floor of a
blind hole. Walls with a slanted or wavy edge where they are shared, as of a
drum cut at a lean or a hole drilled across, are refused as `EdgeOnFace`. A
slot with a drum of the radius of its round end in it is
`BooleanFault::TangentContact`, for the flat sides run into the shared wall. A
plug flush with the faces of its plate leaves its rims in them as circles, and a
wall through one of those, as of a drill that takes the plug out again, is
`EdgeOnFace` too ([enhancements](enhancements.md)).

Rings and drums need not match to stand on one another: a circle of one that is
not one circle with a circle of the other may lie in its flat cap, which leaves
a step there. Where the seams of two drums are in line, the seam vertices of
circles that are near are near too. A gap between the caps of two such drums of
one radius on one axis, of more than the tolerance and less than 100 tolerances,
is then `GuardBandViolation`, and so are two drums on one axis that stand on one
another and whose radii differ by more than the tolerance and less than 100
tolerances. Two drums of one radius on one axis whose caps are sunk into one
another by more than the tolerance, and less than about 100 tolerances, are
`EdgeOnFace`, wherever their seams are. Sunk by exactly the tolerance, the last
bits pick what comes back ([enhancements](enhancements.md)).
Long drums that are slightly tilted on one another can be `TangentContact`
([enhancements](enhancements.md)).

The outline of a region stays as edges of the result: a union does not join the
faces of one plane into one. A tool that only stands on the target of a
subtraction leaves no mark on its faces, which keep their IDs, although an edge
of the target that an edge of the tool meets is cut there.

The order of the operands changes IDs where the outline is one of the second
body's edges, drawn inside a face of the first. That edge is reported as a
`Piece` of the second's, with a new ID. An end of it that is not on a vertex of
the first body is reported as a new vertex, and the second's own vertex there is
removed; an end on a vertex of the first is that vertex, `Merged` with the
second's there, or `Kept` if the second has none. With the operands swapped, the
edge and vertices of the second body are kept with their IDs.

Bodies may touch at a point or along a straight edge without crossing there, as
where two boxes share one corner or part of an edge line, or a wedge stands on
its edge on a face. A subtraction and an intersection give their bodies, and a
result that would touch itself there, as the union of two such bodies would, is
`BooleanFault::NonManifoldResult`.

Bodies may cross along a straight edge that lies in a face of the other, as
where a wedge is sunk into a block to the edges of one of its sides, a drum's
seam lies in the side of a box, or an edge of a box is a line along a drum's
wall. The edge keeps its ID in the result and is reported as kept, or, where it
leaves the face, as a piece. In a flat face the edge may also be a circle or an
ellipse, as said above; elsewhere it must be straight. Where that face or a face
beside a straight edge is a cylinder's wall, the edge must also run along the face
within the angular tolerance. An edge that leans by more is `EdgeOnFace`, even
where all of it is within the linear tolerance of the face.

They may also cross along a stretch that is on an edge of each, as where a wedge
cuts into a block from one of the block's edges, or an edge of a box is on a
drum's seam. The two are then one edge of the result, with a new ID and both as
its parents, and the report tells it as merged. What is left of either edge is
reported as pieces. The two edges must be straight and less than the tolerance
apart over the whole stretch, and where a face there is a cylinder's wall they
must run along each other within the angular tolerance.

A call can also be refused, as `BooleanFault::Unsolved`, where two cylinder
walls cross at a small angle, even far from every vertex. Where a result is built
from several bodies, combining them in another order may work. See "New arcs" in
[enhancements.md](enhancements.md).

`boolean(first, second, operation, options)` makes the `Operation::Union`,
`Intersection` or `Subtraction` of two solids. `first` is the target and
`second` the tool: a subtraction is `first` minus `second`. An empty result is a
body with no shells, separate pieces are one body with several shells, and a
tool that misses leaves the target as it was. The result has passed
`validate_geometry` at the tolerance of the `BooleanOptions`, which does not find
faces that cross each other. Features within 100 tolerances of each other may be
refused.

Give every body of a model a clone of one `IdSource`: bodies numbered apart may
be refused. Both operands are taken by value. Copy one first with
`Body::duplicate` to keep it. A failed call hands both back, through
`BooleanError::into_operands`, with the same entities, IDs and geometry, though
the ID counter that they share may have moved on.

`BooleanResult::report` says what became of each entity of both operands. What
is of neither is made with a `BooleanRole`: an edge where two faces cross, or a
vertex where the two boundaries meet.

```text
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Frame, Line, ParameterRange, Point3, Vector3};
use rcad_kernel::{BooleanFault, BooleanOptions, Inventory, Operation, boolean, extrude_solid};
use numeric::Tolerance;
use std::f64::consts::{PI, TAU};
use topology::{IdSource, MeasureOptions};

let tolerance = Tolerance::default();
let up = Vector3::new(0.0, 0.0, 1.0);
// Every body of a model takes its IDs from a clone of one source.
let ids = IdSource::new();
let extruded = |curves: Vec<ProfileCurve>, height: f64| -> Result<_, Box<dyn std::error::Error>> {
    let profile = Profile::new(curves, vec![], tolerance.angular(), tolerance)?;
    let made = extrude_solid(&profile, up * height, tolerance, ids.clone())?;
    Ok(made.body().duplicate())
};
// A plate of 10 by 10 by 2 mm, and a drill of radius 1 mm right through it.
let corners = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
let edge = |i: usize| Line::between(corners[i], corners[(i + 1) % 4], tolerance);
let outline = (0..4).map(|i| edge(i).map(ProfileCurve::Line));
let plate = extruded(outline.collect::<Result<_, _>>()?, 2.0)?;
let x = Vector3::new(1.0, 0.0, 0.0);
let below = Frame::new(Point3::new(0.0, 0.0, -1.0), up, x, tolerance)?;
let turn = ParameterRange::new(0.0, TAU)?;
let circle = Circle::new(below, 1.0, turn, tolerance)?;
let drill = extruded(vec![ProfileCurve::Circle(circle)], 4.0)?;

// The plate is the target and the drill the tool.
let operands = [Inventory::of(&plate), Inventory::of(&drill)];
let kept = plate.duplicate();
let options = BooleanOptions::default();
let made = boolean(plate, drill, Operation::Subtraction, options.clone())?;
let volume = made.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - (200.0 - 2.0 * PI)).abs() < 1e-9);
made.report().check(&operands, &Inventory::of(made.body()), 0)?;

// A copy has the same numbers, so it is refused, and both come back.
let copy = kept.duplicate();
let error = boolean(kept, copy, Operation::Union, options).unwrap_err();
assert!(matches!(error.fault(), BooleanFault::InvalidOperand { .. }));
let (kept, _copy) = error.into_operands();
assert_eq!(kept.faces().len(), 6);

// A drum of radius 1 mm from the height `z`, its seam turned by `seam`.
let drum = |z: f64, seam: f64, height: f64| -> Result<_, Box<dyn std::error::Error>> {
    let side = Vector3::new(seam.cos(), seam.sin(), 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), up, side, tolerance)?;
    let circle = Circle::new(frame, 1.0, turn, tolerance)?;
    extruded(vec![ProfileCurve::Circle(circle)], height)
};
// A plug fills the drilled hole, and the walls that lay on one another go.
let plug = drum(0.0, 1.0, 2.0)?;
let filled = boolean(made.into_body(), plug, Operation::Union, BooleanOptions::default())?;
let volume = filled.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 200.0).abs() < 1e-9);
// A drum stands on an equal one, turned: the two rims are one.
let (low, high) = (drum(0.0, 0.0, 3.0)?, drum(3.0, 1.0, 2.0)?);
let stack = boolean(low, high, Operation::Union, BooleanOptions::default())?;
let volume = stack.body().volume(&MeasureOptions::default())?;
assert!((volume.value() - 5.0 * PI).abs() < 1e-9);
assert_eq!(stack.body().faces().len(), 4);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Examples

Two of the three runnable examples, in
[`crates/topology/examples/`](../crates/topology/examples), save and load
bodies as JSON. Both need the `serde` feature.

`make_bodies` builds a one-sided square sheet, a unit box and a cylinder with
the Euler operators (and the older two-sided square, for files that still load), and writes each as pretty JSON into a directory:

```bash
cargo run -p rcad-topology --features serde --example make_bodies -- out
```

`modify` loads a body, splits its first four-sided planar face along a
diagonal with one MEF, validates, prints the counts before and after, and
writes the result:

```bash
cargo run -p rcad-topology --features serde --example modify -- crates/topology/examples/data/square_sheet.json out/split.json
```

The JSON output is checked in under
[`crates/topology/examples/data/`](../crates/topology/examples/data), and
`crates/topology/tests/examples.rs` checks that the examples still write it
byte for byte.
