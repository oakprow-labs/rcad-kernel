//! Behavioural tests for `tangent_mismatch`: the largest gap, and the largest
//! angle between normals, along a shared boundary. Every expected value is
//! worked out by hand in the comment beside it. Each success is also run with
//! the two sides swapped, which must give an equal result, bit for bit.

use numeric::Tolerance;
use rcad_geometry::{
    BoundarySide, BoundingBox, Curve2, Curve2Derivatives, Cylinder, Frame, GeometryError, Line2,
    NormalScale, ParameterRange, PathSide, Plane, Point2, Point3, Side, Surface,
    SurfaceDerivatives, TangentMismatch, Vector2, Vector3, curvature_mismatch, tangent_mismatch,
};
use std::any::Any;
use std::f64::consts::{FRAC_PI_2 as H, PI, TAU};

use PathSide::{Left, Right};

const RADII: [f64; 4] = [1e-2, 1.0, 7.0, 1e6];
/// How far the pair is moved from the origin in the "far" runs.
const FAR: f64 = 1e5;
const EPS: f64 = f64::EPSILON;
const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Y: Vector3 = Vector3::new(0.0, 1.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn tol() -> Tolerance {
    Tolerance::default()
}

fn near(actual: f64, expected: f64, bound: f64) {
    assert!(
        (actual - expected).abs() <= bound,
        "{actual} is not within {bound} of {expected}"
    );
}

// ---- fixtures ----

/// A point and `S_u, S_v, S_uu, S_uv, S_vv`.
type Partials = (Point3, [Vector3; 5]);

/// A surface from a closed form of `(u, v, u side, v side)`.
struct Fx {
    u: ParameterRange,
    v: ParameterRange,
    u_breaks: Vec<f64>,
    v_breaks: Vec<f64>,
    f: Box<dyn Fn(f64, f64, Side, Side) -> Partials>,
}

impl Fx {
    fn new(
        u: (f64, f64),
        v: (f64, f64),
        f: impl Fn(f64, f64, Side, Side) -> Partials + 'static,
    ) -> Self {
        Self {
            u: range(u.0, u.1),
            v: range(v.0, v.1),
            u_breaks: Vec::new(),
            v_breaks: Vec::new(),
            f: Box::new(f),
        }
    }

    fn breaks(mut self, u: &[f64], v: &[f64]) -> Self {
        self.u_breaks = u.to_vec();
        self.v_breaks = v.to_vec();
        self
    }
}

fn check_side(domain: ParameterRange, x: f64, side: Side) -> Result<(), GeometryError> {
    domain.check(x)?;
    let leaves = match side {
        Side::After => x == domain.end(),
        Side::Before => x == domain.start(),
    };
    if leaves {
        Err(GeometryError::SideOutOfDomain { parameter: x, side })
    } else {
        Ok(())
    }
}

impl Surface for Fx {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<
        std::sync::Arc<dyn rcad_geometry::Surface + Send + Sync>,
        rcad_geometry::GeometryError,
    > {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        self.u
    }

    fn v_domain(&self) -> ParameterRange {
        self.v
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.u.check(u)?;
        self.v.check(v)?;
        Ok((self.f)(u, v, Side::After, Side::After).0)
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        let side = |x: f64, d: ParameterRange| {
            if x == d.end() {
                Side::Before
            } else {
                Side::After
            }
        };
        self.derivatives_from(u, v, order, side(u, self.u), side(v, self.v))
    }

    fn derivatives_from(
        &self,
        u: f64,
        v: f64,
        order: usize,
        u_side: Side,
        v_side: Side,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        check_side(self.u, u, u_side)?;
        check_side(self.v, v, v_side)?;
        if order > 2 {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: 2,
            });
        }
        let (point, d) = (self.f)(u, v, u_side, v_side);
        SurfaceDerivatives::from_fn(point, order, |i, j| match (i, j) {
            (1, 0) => d[0],
            (0, 1) => d[1],
            (2, 0) => d[2],
            (1, 1) => d[3],
            (0, 2) => d[4],
            _ => Vector3::ZERO,
        })
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        let d = self.derivatives(u, v, 1)?;
        let cross = d.get(1, 0).unwrap().cross(d.get(0, 1).unwrap());
        cross
            .normalized()
            .map_err(|_| GeometryError::UndefinedNormal { u, v })
    }

    fn u_breaks(&self) -> Vec<f64> {
        self.u_breaks.clone()
    }

    fn v_breaks(&self) -> Vec<f64> {
        self.v_breaks.clone()
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        Err(GeometryError::NonFiniteBoundingBox)
    }
}

/// A position and a first derivative in parameter space.
type Moving = ((f64, f64), (f64, f64));

/// A path from a closed form of `(t, side)`: position, then first derivative.
struct Path {
    domain: ParameterRange,
    breaks: Vec<f64>,
    f: Box<dyn Fn(f64, Side) -> Moving>,
}

impl Path {
    fn new(t: (f64, f64), breaks: &[f64], f: impl Fn(f64, Side) -> Moving + 'static) -> Self {
        Self {
            domain: range(t.0, t.1),
            breaks: breaks.to_vec(),
            f: Box::new(f),
        }
    }
}

impl Curve2 for Path {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.domain.check(t)?;
        let ((u, v), _) = (self.f)(t, Side::After);
        Ok(Point2::new(u, v))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let side = if t == self.domain.end() {
            Side::Before
        } else {
            Side::After
        };
        self.derivatives_from(t, order, side)
    }

    fn derivatives_from(
        &self,
        t: f64,
        order: usize,
        side: Side,
    ) -> Result<Curve2Derivatives, GeometryError> {
        check_side(self.domain, t, side)?;
        let ((u, v), (du, dv)) = (self.f)(t, side);
        Curve2Derivatives::from_fn(Point2::new(u, v), order, |k| {
            if k == 1 {
                Vector2::new(du, dv)
            } else {
                Vector2::ZERO
            }
        })
    }

    fn breaks(&self) -> Vec<f64> {
        self.breaks.clone()
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

fn line(origin: (f64, f64), velocity: (f64, f64), t: (f64, f64)) -> Line2 {
    Line2::new(
        Point2::new(origin.0, origin.1),
        Vector2::new(velocity.0, velocity.1),
        range(t.0, t.1),
    )
    .unwrap()
}

fn scale(r: f64) -> NormalScale {
    NormalScale::new(r, r, r).unwrap()
}

fn side<'a>(
    surface: &'a dyn Surface,
    path: &'a dyn Curve2,
    interior: PathSide,
    scale: NormalScale,
) -> BoundarySide<'a> {
    BoundarySide {
        surface,
        path,
        interior,
        scale,
    }
}

/// `r (cos u cos v, sin u cos v, sin v)` with its partials by hand:
/// `S_u = r (-sin u cos v, cos u cos v, 0)`,
/// `S_v = r (-cos u sin v, -sin u sin v, cos v)`,
/// `S_uu = r (-cos u cos v, -sin u cos v, 0)`,
/// `S_uv = r (sin u sin v, -cos u sin v, 0)`,
/// `S_vv = r (-cos u cos v, -sin u cos v, -sin v)`.
fn sphere_partials(r: f64, u: f64, v: f64) -> Partials {
    let (su, cu, sv, cv) = (u.sin(), u.cos(), v.sin(), v.cos());
    (
        Point3::new(r * cu * cv, r * su * cv, r * sv),
        [
            Vector3::new(-su * cv, cu * cv, 0.0) * r,
            Vector3::new(-cu * sv, -su * sv, cv) * r,
            Vector3::new(-cu * cv, -su * cv, 0.0) * r,
            Vector3::new(su * sv, -cu * sv, 0.0) * r,
            Vector3::new(-cu * cv, -su * cv, -sv) * r,
        ],
    )
}

/// A sphere with its normal outwards.
fn sphere(r: f64, u: (f64, f64), v: (f64, f64)) -> Fx {
    Fx::new(u, v, move |u, v, _, _| sphere_partials(r, u, v))
}

fn flat_scale() -> NormalScale {
    scale(1.0)
}

/// The result, after checking that swapping the sides gives an equal one,
/// bit for bit.
fn run(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    n: usize,
    tolerance: Tolerance,
) -> Result<TangentMismatch, GeometryError> {
    let forward = tangent_mismatch(a, b, range, n, tolerance);
    let backward = tangent_mismatch(b, a, range, n, tolerance);
    match (&forward, &backward) {
        (Ok(x), Ok(y)) => {
            assert_eq!(x, y, "the result depends on the order of the sides");
            assert_eq!(x.gap.value.to_bits(), y.gap.value.to_bits());
            assert_eq!(x.gap.parameter.to_bits(), y.gap.parameter.to_bits());
            assert_eq!(
                x.angle.map(|w| (w.value.to_bits(), w.parameter.to_bits())),
                y.angle.map(|w| (w.value.to_bits(), w.parameter.to_bits())),
            );
        }
        (Err(x), Err(y)) => assert_eq!(x, y, "the error depends on the order of the sides"),
        _ => panic!("only one order failed: {forward:?} and {backward:?}"),
    }
    forward
}

fn angle(m: &TangentMismatch) -> f64 {
    m.angle.expect("a normal pair was compared").value
}

fn cylinder_scale(r: f64) -> NormalScale {
    NormalScale::new(r, r, 1.0).unwrap()
}

fn point(c: f64) -> Point3 {
    Point3::new(c, c, c)
}

// ---- a rigid move and turn of a closed form ----

/// A turn about `x` by `tilt`, then about `z` by `turn`, then a shift.
#[derive(Clone, Copy)]
struct Rigid {
    tilt: f64,
    turn: f64,
    shift: Vector3,
}

impl Rigid {
    const NONE: Self = Self {
        tilt: 0.0,
        turn: 0.0,
        shift: Vector3::ZERO,
    };

    fn vector(&self, v: Vector3) -> Vector3 {
        let (st, ct) = self.tilt.sin_cos();
        let (v_y, v_z) = (v.y * ct - v.z * st, v.y * st + v.z * ct);
        let (ss, cs) = self.turn.sin_cos();
        Vector3::new(v.x * cs - v_y * ss, v.x * ss + v_y * cs, v_z)
    }

    fn point(&self, p: Point3) -> Point3 {
        let v = self.vector(Vector3::new(p.x, p.y, p.z));
        Point3::new(v.x + self.shift.x, v.y + self.shift.y, v.z + self.shift.z)
    }
}

/// `inner` carried by `rigid`: the points move and turn, the partials turn.
fn carried(
    rigid: Rigid,
    inner: impl Fn(f64, f64, Side, Side) -> Partials + 'static,
) -> impl Fn(f64, f64, Side, Side) -> Partials + 'static {
    move |u, v, us, vs| {
        let (p, d) = inner(u, v, us, vs);
        (rigid.point(p), d.map(|w| rigid.vector(w)))
    }
}

/// The same closed form with `-u` for `u`: its normal points the other way.
fn inside_out(
    inner: impl Fn(f64, f64, Side, Side) -> Partials + 'static,
) -> impl Fn(f64, f64, Side, Side) -> Partials + 'static {
    move |u, v, us, vs| {
        let (p, d) = inner(-u, v, us, vs);
        (p, [d[0] * -1.0, d[1], d[2], d[3] * -1.0, d[4]])
    }
}

/// `(r cos u, r sin u, v)`: `S_u = r (-sin u, cos u, 0)`, `S_v = (0, 0, 1)`,
/// `S_uu = r (-cos u, -sin u, 0)`, the rest of order two zero. Its normal
/// `S_u x S_v = r (cos u, sin u, 0)` points outwards.
fn cylinder_partials(r: f64, u: f64, v: f64) -> Partials {
    let (s, c) = u.sin_cos();
    (
        Point3::new(r * c, r * s, v),
        [
            Vector3::new(-s, c, 0.0) * r,
            Z,
            Vector3::new(-c, -s, 0.0) * r,
            Vector3::ZERO,
            Vector3::ZERO,
        ],
    )
}

/// `(u, v, g(u) + k(u) v)`, from `g`, `k` and their derivatives as
/// `(value, slope)`. On the line `v = 0`: the point is `(u, 0, g)`,
/// `S_u = (1, 0, g')`, `S_v = (0, 1, k)`, so `S_u x S_v = (-g', -k, 1)` and
/// the angle to `(0, 0, 1)` is `atan(sqrt(g'^2 + k^2))`.
fn sheet(
    u: (f64, f64),
    v: (f64, f64),
    g: impl Fn(f64) -> (f64, f64) + 'static,
    k: impl Fn(f64) -> (f64, f64) + 'static,
) -> Fx {
    Fx::new(u, v, move |u, v, _, _| {
        let ((gv, gs), (kv, ks)) = (g(u), k(u));
        (
            Point3::new(u, v, gv + kv * v),
            [
                Vector3::new(1.0, 0.0, gs + ks * v),
                Vector3::new(0.0, 1.0, kv),
                Vector3::ZERO,
                Vector3::new(0.0, 0.0, ks),
                Vector3::ZERO,
            ],
        )
    })
}

fn zero(_: f64) -> (f64, f64) {
    (0.0, 0.0)
}

/// The sheet over `v` in `[-1, 0]`: below the line `v = 0`.
fn below(g: impl Fn(f64) -> (f64, f64) + 'static, k: impl Fn(f64) -> (f64, f64) + 'static) -> Fx {
    sheet((0.0, 1.0), (-1.0, 0.0), g, k)
}

/// The flat sheet over `v` in `[0, 1]`: above the line `v = 0`.
fn above() -> Fx {
    sheet((0.0, 1.0), (0.0, 1.0), zero, zero)
}

fn along_u() -> Line2 {
    line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
}

// ---- (a) two halves of a sphere ----

fn offsets() -> [f64; 2] {
    [0.0, FAR]
}

/// A closed form carried by a shift of `c` along each axis.
fn far(c: f64) -> Rigid {
    Rigid {
        shift: Vector3::new(c, c, c),
        ..Rigid::NONE
    }
}

#[test]
fn two_halves_of_a_sphere_along_the_equator_match() {
    for r in RADII {
        for c in offsets() {
            let carry = far(c);
            let upper = Fx::new(
                (0.0, TAU),
                (0.0, H),
                carried(carry, move |u, v, _, _| sphere_partials(r, u, v)),
            );
            let lower = Fx::new(
                (0.0, TAU),
                (-H, 0.0),
                carried(carry, move |u, v, _, _| sphere_partials(r, u, v)),
            );
            let path = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
            let a = side(&upper, &path, Left, scale(r));
            let b = side(&lower, &path, Right, scale(r));
            let m = run(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
            // On the equator both halves are the same points, so the gap is
            // a few ulps of the largest coordinate and the normals, from the
            // same partials, are the same unit vector: the angle is 0.
            assert!(
                m.gap.value <= 8.0 * EPS * (r + c),
                "{r} {c}: {}",
                m.gap.value
            );
            assert!(angle(&m) <= 1e-15, "{r} {c}: {}", angle(&m));
            assert_eq!((m.compared, m.skipped), (33, 0));
        }
    }
}

fn meridian(r: f64, c: f64) -> (Fx, Fx, Line2) {
    let carry = far(c);
    (
        Fx::new(
            (0.0, 1.0),
            (-H, H),
            carried(carry, move |u, v, _, _| sphere_partials(r, u, v)),
        ),
        Fx::new(
            (-1.0, 0.0),
            (-H, H),
            carried(carry, move |u, v, _, _| sphere_partials(r, u, v)),
        ),
        line((0.0, 0.0), (0.0, 1.0), (-H, H)),
    )
}

#[test]
fn a_meridian_skips_its_two_poles_and_still_measures_the_gap_there() {
    for r in RADII {
        for c in offsets() {
            let (right, left, path) = meridian(r, c);
            let a = side(&right, &path, Right, scale(r));
            let b = side(&left, &path, Left, scale(r));
            // Samples at -H + k pi / 32. The first and the last are the poles
            // (`S_u` is 0 there up to cos(pi/2) ~ 6e-17), the rest have
            // |S_u x S_v| = r^2 cos v, far above the threshold.
            let m = run(&a, &b, range(-H, H), 33, tol()).unwrap();
            assert_eq!((m.compared, m.skipped), (31, 2), "{r} {c}");
            assert!(
                m.gap.value <= 8.0 * EPS * (r + c),
                "{r} {c}: {}",
                m.gap.value
            );
            assert!(angle(&m) <= 1e-15, "{r} {c}: {}", angle(&m));
            // Three samples: pole, equator, pole.
            let m = run(&a, &b, range(-H, H), 3, tol()).unwrap();
            assert_eq!((m.compared, m.skipped), (1, 2));
            // Two samples, both poles: no angle, which is not a match; the
            // gap is still there.
            let m = run(&a, &b, range(-H, H), 2, tol()).unwrap();
            assert_eq!((m.angle, m.compared, m.skipped), (None, 0, 2));
            assert!(m.gap.value <= 8.0 * EPS * (r + c));
        }
    }
}

#[test]
fn the_gap_is_measured_at_a_pole_where_the_normal_is_not() {
    for r in RADII {
        // The second half is lifted by `h ((sin v + 1) / 2)^4` along z: 0 at
        // the south pole (sin v = -1) and `h` at the north pole (sin v = 1),
        // and below `h (1 - 1e-2)` at the sample before it
        // (sin(pi/2 - pi/32) = cos(pi/32) = 0.99518, so (1.99518 / 2)^4 =
        // 0.99038). The partials are the sphere's, which is fine: the normal
        // of the first half is undefined at the north pole, and that sample
        // is where the gap peaks.
        let h = r / 4.0;
        let (right, _, path) = meridian(r, 0.0);
        let lifted = Fx::new((-1.0, 0.0), (-H, H), move |u, v, _, _| {
            let (p, d) = sphere_partials(r, u, v);
            let lift = h * ((v.sin() + 1.0) / 2.0).powi(4);
            (Point3::new(p.x, p.y, p.z + lift), d)
        });
        let a = side(&right, &path, Right, scale(r));
        let b = side(&lifted, &path, Left, scale(r));
        let m = run(&a, &b, range(-H, H), 33, tol()).unwrap();
        near(m.gap.value, h, 8.0 * EPS * (r + h));
        near(m.gap.parameter, H, 1e-15);
        assert_eq!(m.skipped, 2);
    }
}

// ---- (b) a plane tangent to a cylinder, turned about the line ----

/// The unit vector at `theta` from `x` towards `y`, exact at 0, pi/2 and pi.
fn unit(theta: f64) -> Vector3 {
    if theta == 0.0 {
        X
    } else if theta == H {
        Y
    } else if theta == PI {
        Vector3::new(-1.0, 0.0, 0.0)
    } else {
        Vector3::new(theta.cos(), theta.sin(), 0.0)
    }
}

const THETAS: [f64; 8] = [0.0, 1e-12, 1e-8, 1e-3, 0.5, H, PI - 1e-3, PI];

#[test]
fn a_plane_tangent_to_a_cylinder_turned_about_the_line() {
    for r in RADII {
        for c in offsets() {
            for theta in THETAS {
                // The cylinder `(c + r cos u, c + r sin u, c + v)` at `u = 0`
                // has `S_u x S_v = r (1, 0, 0)` and contains the line
                // `(c + r, c, c + t)`. The plane through that line with
                // normal `n = (cos theta, sin theta, 0)`, `x = z` and so
                // `y = n x z = (sin theta, -cos theta, 0)`, has
                // `S_u x S_v = z x y = (cos theta, sin theta, 0) = n`, so the
                // angle between the normals is theta.
                let cyl = Cylinder::new(
                    Frame::new(point(c), Z, X, tol()).unwrap(),
                    r,
                    ParameterRange::FULL_TURN,
                    range(0.0, 1.0),
                    tol(),
                )
                .unwrap();
                let origin = Point3::new(c + r, c, c);
                let tilted = Plane::new(
                    Frame::new(origin, unit(theta), Z, tol()).unwrap(),
                    range(0.0, 1.0),
                    range(0.0, 1.0),
                    tol(),
                )
                .unwrap();
                let up_the_line = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
                let along = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
                // The cylinder's interior is `u > 0`, to the right of a path
                // along +v; the plane's is `v > 0`, to the left of one
                // along +u. Different sides: the normals are compared as
                // they are.
                let a = side(&cyl, &up_the_line, Right, cylinder_scale(r));
                let b = side(&tilted, &along, Left, flat_scale());
                let m = run(&a, &b, range(0.0, 1.0), 17, tol()).unwrap();
                assert_eq!((m.compared, m.skipped), (17, 0), "{r} {c} {theta}");
                assert!(
                    m.gap.value <= 4.0 * EPS * (r + 2.0 * c + 1.0),
                    "{r} {c} {theta}: {}",
                    m.gap.value
                );
                let found = angle(&m);
                if theta == 0.0 || theta == PI {
                    // The normals are exactly equal, or exactly opposite.
                    assert_eq!(found, theta, "{r} {c}");
                } else {
                    near(found, theta, 4e-16);
                }
            }
        }
    }
}

// ---- (c) two patches moved apart ----

#[test]
fn two_patches_moved_apart_by_a_known_vector() {
    for d in [1e-9, 1e-5, 1.0, 1e3] {
        for (name, dir) in [("along", X), ("across", Y), ("normal", Z)] {
            for c in offsets() {
                let from = |o: Point3| {
                    Plane::new(
                        Frame::new(o, Z, X, tol()).unwrap(),
                        range(0.0, 1.0),
                        range(-1.0, 1.0),
                        tol(),
                    )
                    .unwrap()
                };
                let first = from(point(c));
                let second = from(Point3::new(c + d * dir.x, c + d * dir.y, c + d * dir.z));
                // Both take the line `v = 0`, `u = t`; the second is `d` away
                // from the first at every `t`.
                let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
                let a = side(&first, &path, Left, flat_scale());
                let b = side(&second, &path, Right, flat_scale());
                let m = run(&a, &b, range(0.0, 1.0), 33, tol()).unwrap();
                // The positions are sums with a coordinate of size up to
                // `c + d + 1`, so each is good to an ulp of that.
                near(m.gap.value, d, 4.0 * EPS * (c + d + 2.0));
                // The same frame arithmetic on both: X x Y = Z, exactly.
                assert_eq!(m.angle.unwrap().value, 0.0, "{name} {d} {c}");
                assert_eq!((m.compared, m.skipped), (33, 0));
            }
        }
    }
}

// ---- (d) the seam of one surface ----

#[test]
fn the_seam_of_a_full_turn_cylinder_matches_itself() {
    for r in RADII {
        for c in offsets() {
            let cyl = Cylinder::new(
                Frame::new(point(c), Z, X, tol()).unwrap(),
                r,
                ParameterRange::FULL_TURN,
                range(0.0, 1.0),
                tol(),
            )
            .unwrap();
            let start = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
            let end = line((TAU, 0.0), (0.0, 1.0), (0.0, 1.0));
            // Along +v, `u > 0` is on the right of the path at `u = 0`, and
            // `u < 2 pi` on the left of the one at `u = 2 pi`.
            let a = side(&cyl, &start, Right, cylinder_scale(r));
            let b = side(&cyl, &end, Left, cylinder_scale(r));
            let m = run(&a, &b, range(0.0, 1.0), 17, tol()).unwrap();
            // sin(2 pi) = -2.449e-16, so the point at the end is `r * 2.4e-16`
            // off in y (lost entirely beside a coordinate of `c`), and the
            // normals differ by that much of an angle.
            assert!(m.gap.value <= 4.0 * EPS * r, "{r} {c}: {}", m.gap.value);
            assert!(angle(&m) <= 1e-15, "{r} {c}: {}", angle(&m));
            assert_eq!((m.compared, m.skipped), (17, 0));
        }
    }
}

// ---- properties ----

#[test]
fn a_surface_and_its_inside_out_copy_measure_the_same() {
    for r in RADII {
        for theta in [1e-8, 0.5, H, PI - 1e-3] {
            let n = unit(theta);
            let tilted = Fx::new((0.0, 1.0), (0.0, 1.0), move |u, v, _, _| {
                // The plane through `(r, 0, 0)` with `x = z`, `y = n x z`.
                let y = n.cross(Z);
                (
                    Point3::new(r + v * y.x, v * y.y, u),
                    [Z, y, Vector3::ZERO, Vector3::ZERO, Vector3::ZERO],
                )
            });
            let up_the_line = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
            let along = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
            let plain = Fx::new((0.0, TAU), (0.0, 1.0), move |u, v, _, _| {
                cylinder_partials(r, u, v)
            });
            // `u` negated: the same points, the normal turned round. The
            // path at `u = 0` is now at the end of the domain, and the
            // interior `u' < 0` is on the left, not the right.
            let flipped = Fx::new(
                (-TAU, 0.0),
                (0.0, 1.0),
                inside_out(move |u, v, _, _| cylinder_partials(r, u, v)),
            );
            let other = side(&tilted, &along, Left, flat_scale());
            let a = side(&plain, &up_the_line, Right, cylinder_scale(r));
            let a_flipped = side(&flipped, &up_the_line, Left, cylinder_scale(r));
            let m = run(&a, &other, range(0.0, 1.0), 17, tol()).unwrap();
            let m_flipped = run(&a_flipped, &other, range(0.0, 1.0), 17, tol()).unwrap();
            // Negating both `n_a` and the flip of `n_b` leaves the cross
            // product's length and the dot product as they were, bit for bit.
            assert_eq!(m, m_flipped, "{r} {theta}");
            near(angle(&m), theta, 4e-16);
        }
    }
}

/// A pair along the line `v = 0` with a gap and a tilt that vary along it.
fn wavy_pair() -> (Fx, Fx) {
    (
        above(),
        below(
            |u| (0.1 * (5.0 * u).sin() + 0.1 * u, 0.5 * (5.0 * u).cos() + 0.1),
            |u| (0.4 * (3.0 * u).cos(), -1.2 * (3.0 * u).sin()),
        ),
    )
}

#[test]
fn a_rigid_move_and_turn_of_the_pair_changes_nothing() {
    let carries = [
        Rigid {
            tilt: 0.0,
            turn: 0.0,
            shift: Vector3::new(FAR, -2.0 * FAR, 3e4),
        },
        Rigid {
            tilt: 0.7,
            turn: -1.9,
            shift: Vector3::ZERO,
        },
        Rigid {
            tilt: 2.5,
            turn: 0.3,
            shift: Vector3::new(-FAR, FAR, FAR),
        },
    ];
    let (flat, bent) = wavy_pair();
    let path = along_u();
    let (a, b) = (
        side(&flat, &path, Left, flat_scale()),
        side(&bent, &path, Right, flat_scale()),
    );
    let still = run(&a, &b, range(0.0, 1.0), 33, tol()).unwrap();
    assert!(still.gap.value > 0.05 && angle(&still) > 0.1);
    for carry in carries {
        let moved_flat = Fx::new(
            (0.0, 1.0),
            (0.0, 1.0),
            carried(carry, |u, v, _, _| {
                (
                    Point3::new(u, v, 0.0),
                    [X, Y, Vector3::ZERO, Vector3::ZERO, Vector3::ZERO],
                )
            }),
        );
        let g = |u: f64| (0.1 * (5.0 * u).sin() + 0.1 * u, 0.5 * (5.0 * u).cos() + 0.1);
        let k = |u: f64| (0.4 * (3.0 * u).cos(), -1.2 * (3.0 * u).sin());
        let moved_bent = Fx::new(
            (0.0, 1.0),
            (-1.0, 0.0),
            carried(carry, move |u, v, _, _| {
                let ((gv, gs), (kv, ks)) = (g(u), k(u));
                (
                    Point3::new(u, v, gv + kv * v),
                    [
                        Vector3::new(1.0, 0.0, gs + ks * v),
                        Vector3::new(0.0, 1.0, kv),
                        Vector3::ZERO,
                        Vector3::new(0.0, 0.0, ks),
                        Vector3::ZERO,
                    ],
                )
            }),
        );
        let (a, b) = (
            side(&moved_flat, &path, Left, flat_scale()),
            side(&moved_bent, &path, Right, flat_scale()),
        );
        let moved = run(&a, &b, range(0.0, 1.0), 33, tol()).unwrap();
        // A point `FAR` out is good to `FAR * eps` = 2e-11; the angle sees
        // only the turn of the partials, a few ulps.
        near(moved.gap.value, still.gap.value, 1e-10);
        near(angle(&moved), angle(&still), 1e-13);
        assert_eq!((moved.compared, moved.skipped), (33, 0));
    }
}

#[test]
fn more_samples_never_lower_the_gap_or_the_angle() {
    let (flat, bent) = wavy_pair();
    let path = along_u();
    let a = side(&flat, &path, Left, flat_scale());
    let b = side(&bent, &path, Right, flat_scale());
    let mut n = 2;
    let mut last = run(&a, &b, range(0.0, 1.0), n, tol()).unwrap();
    let mut grew = false;
    while n < 130 {
        n = 2 * n - 1;
        // The samples of `n` are among those of `2n - 1`: same `i / (n - 1)`.
        let next = run(&a, &b, range(0.0, 1.0), n, tol()).unwrap();
        assert!(next.gap.value >= last.gap.value, "gap at {n}");
        assert!(angle(&next) >= angle(&last), "angle at {n}");
        grew |= next.gap.value > last.gap.value || angle(&next) > angle(&last);
        last = next;
    }
    assert!(grew, "a wave that no sampling resolves would prove nothing");
}

#[test]
fn compared_and_skipped_add_up_to_every_sample() {
    // Breaks of both surfaces at `u = 0.5` cut the path into two pieces.
    let make = |v: (f64, f64)| sheet((0.0, 1.0), v, zero, |u| (0.3 * u, 0.3)).breaks(&[0.5], &[]);
    let (top, bottom) = (make((0.0, 1.0)), make((-1.0, 0.0)));
    let path = along_u();
    let a = side(&top, &path, Left, flat_scale());
    let b = side(&bottom, &path, Right, flat_scale());
    for n in [0, 1, 2, 3, 7, 33] {
        let m = run(&a, &b, range(0.0, 1.0), n, tol()).unwrap();
        // Two pieces of `max(n, 2)` samples each.
        assert_eq!(m.compared + m.skipped, 2 * n.max(2), "n = {n}");
    }
    // With poles among them: 33 samples, two of them undefined.
    let (right, left, path) = meridian(1.0, 0.0);
    let a = side(&right, &path, Right, scale(1.0));
    let b = side(&left, &path, Left, scale(1.0));
    for n in [0, 1, 2, 3, 33] {
        let m = run(&a, &b, range(-H, H), n, tol()).unwrap();
        assert_eq!(m.compared + m.skipped, n.max(2), "n = {n}");
    }
}

#[test]
fn the_gap_obeys_the_triangle_inequality_over_three_surfaces() {
    let offsets: [fn(f64) -> (f64, f64); 3] = [
        zero,
        |u| (0.3 * (3.0 * u).sin(), 0.9 * (3.0 * u).cos()),
        |u| (0.2 * u - 0.1, 0.2),
    ];
    let surfaces = offsets.map(|g| below(g, zero));
    let path = along_u();
    let gap = |i: usize, j: usize| {
        let a = side(&surfaces[i], &path, Right, flat_scale());
        let b = side(&surfaces[j], &path, Right, flat_scale());
        run(&a, &b, range(0.0, 1.0), 33, tol()).unwrap().gap.value
    };
    for (i, j, k) in [(0, 1, 2), (1, 0, 2), (0, 2, 1)] {
        // gap(i, k) <= gap(i, j) + gap(j, k), for any sampled maximum, with
        // a few ulps for the rounding of each distance.
        assert!(
            gap(i, k) <= gap(i, j) + gap(j, k) + 8.0 * EPS,
            "{i} {j} {k}: {} {} {}",
            gap(i, k),
            gap(i, j),
            gap(j, k)
        );
    }
    // And they are not all zero: the three are distinct.
    assert!(gap(0, 1) > 0.1 && gap(0, 2) > 0.05 && gap(1, 2) > 0.05);
}

// ---- agreement with curvature_mismatch ----

#[test]
fn the_counts_agree_with_curvature_mismatch_where_both_apply() {
    for r in [1.0, 7.0] {
        let (right, left, path) = meridian(r, 0.0);
        let a = side(&right, &path, Right, scale(r));
        let b = side(&left, &path, Left, scale(r));
        let tangent = run(&a, &b, range(-H, H), 33, tol()).unwrap();
        let curvature = curvature_mismatch(&a, &b, range(-H, H), 33, tol()).unwrap();
        assert!(tangent.gap.value < tol().linear());
        assert_eq!(
            (tangent.compared, tangent.skipped),
            (curvature.compared, curvature.skipped)
        );
        assert_eq!((tangent.compared, tangent.skipped), (31, 2));

        let upper = sphere(r, (0.0, TAU), (0.0, H));
        let lower = sphere(r, (0.0, TAU), (-H, 0.0));
        let equator = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
        let a = side(&upper, &equator, Left, scale(r));
        let b = side(&lower, &equator, Right, scale(r));
        let tangent = run(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
        let curvature = curvature_mismatch(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
        assert_eq!(
            (tangent.compared, tangent.skipped),
            (curvature.compared, curvature.skipped)
        );
    }
}

#[test]
fn a_path_with_no_direction_is_not_skipped() {
    // `u = t^2`: the speed is 0 at `t = 0`. The curvature measure leaves that
    // sample out; the angle does not use the direction, so this one keeps it.
    let top = sheet((0.0, 1.0), (0.0, 1.0), zero, zero);
    let bottom = sheet((0.0, 1.0), (-1.0, 0.0), zero, zero);
    let slow = Path::new((0.0, 1.0), &[], |t, _| ((t * t, 0.0), (2.0 * t, 0.0)));
    let a = side(&top, &slow, Left, flat_scale());
    let b = side(&bottom, &slow, Right, flat_scale());
    let tangent = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    assert_eq!((tangent.compared, tangent.skipped), (5, 0));
    let curvature = curvature_mismatch(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    assert_eq!((curvature.compared, curvature.skipped), (4, 1));
}

// ---- where the worst is ----

#[test]
fn the_worst_parameters_are_reported_for_a_known_peak() {
    // `g = 0.2 - 0.1 (u - 0.75)^2`, so the gap is `g` and peaks at `u = 0.75`
    // with exactly 0.2 (the point differs only in z, by `g + k * 0`).
    // `k = 0.8 - |u - 0.5|`. The angle is `atan(sqrt(g'^2 + k^2))` with
    // `g' = -0.2 (u - 0.75)`; at u = 0, 0.25, 0.5, 0.75, 1 that is
    //   u = 0:    sqrt(0.15^2 + 0.3^2)   = sqrt(0.1125)
    //   u = 0.25: sqrt(0.10^2 + 0.55^2)  = sqrt(0.3125)
    //   u = 0.5:  sqrt(0.05^2 + 0.8^2)   = sqrt(0.6425)  <- the largest
    //   u = 0.75: sqrt(0^2    + 0.55^2)  = sqrt(0.3025)
    //   u = 1:    sqrt(0.05^2 + 0.3^2)   = sqrt(0.0925)
    // and atan(sqrt(0.6425)) = 0.6756920330275948 (Python, math.atan).
    let flat = above();
    let peaked = below(
        |u| (0.2 - 0.1 * (u - 0.75) * (u - 0.75), -0.2 * (u - 0.75)),
        |u| (0.8 - (u - 0.5).abs(), if u < 0.5 { 1.0 } else { -1.0 }),
    );
    let path = along_u();
    let a = side(&flat, &path, Left, flat_scale());
    let b = side(&peaked, &path, Right, flat_scale());
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    near(m.gap.value, 0.2, 1e-16);
    assert_eq!(m.gap.parameter, 0.75);
    let worst = m.angle.unwrap();
    near(worst.value, 0.6756920330275948, 1e-15);
    assert_eq!(worst.parameter, 0.5);
}

#[test]
fn a_tie_goes_to_the_first_sample_for_gap_and_angle() {
    // A constant gap of 0.25 (z) and a constant tilt `k = 0.5`: the sample
    // values are equal, up to rounding, so only an exact tie is asserted:
    // the gap is exactly 0.25 at every sample, and the normals are the same
    // bit pattern at every sample.
    let flat = above();
    let steady = below(|_| (0.25, 0.0), |_| (0.5, 0.0));
    let path = along_u();
    let a = side(&flat, &path, Left, flat_scale());
    let b = side(&steady, &path, Right, flat_scale());
    let m = run(&a, &b, range(0.0, 1.0), 9, tol()).unwrap();
    assert_eq!((m.gap.value, m.gap.parameter), (0.25, 0.0));
    assert_eq!(m.angle.unwrap().parameter, 0.0);
}
