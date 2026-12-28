//! Behavioural tests for `curvature_mismatch`. Every expected value is worked
//! out by hand in the comment beside it. Each success is also run with the
//! two sides swapped, which must give an equal result.

use numeric::Tolerance;
use rcad_geometry::{
    BoundarySide, BoundingBox, Circle2, CurvatureMismatch, Curve2, Curve2Derivatives, Cylinder,
    Frame, GeometryError, Line2, NormalScale, ParameterRange, PathSide, Plane, Point2, Point3,
    Side, Surface, SurfaceDerivatives, Vector2, Vector3, Winding, curvature_mismatch,
};
use std::any::Any;
use std::f64::consts::{FRAC_PI_2 as H, TAU};

use PathSide::{Left, Right};

const RADII: [f64; 4] = [1e-2, 1.0, 7.0, 1e6];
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
    error: Option<GeometryError>,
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
            error: None,
        }
    }

    fn breaks(mut self, u: &[f64], v: &[f64]) -> Self {
        self.u_breaks = u.to_vec();
        self.v_breaks = v.to_vec();
        self
    }

    fn failing(mut self, error: GeometryError) -> Self {
        self.error = Some(error);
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
        if let Some(error) = self.error {
            return Err(error);
        }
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

fn frame() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), Z, X, Tolerance::default()).unwrap()
}

fn plane(u: (f64, f64), v: (f64, f64)) -> Plane {
    Plane::new(frame(), range(u.0, u.1), range(v.0, v.1), tol()).unwrap()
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

/// The same sphere with `-u` for `u`, so its normal points inwards.
fn mirrored(r: f64, u: (f64, f64), v: (f64, f64)) -> Fx {
    Fx::new(u, v, move |u, v, _, _| {
        let (p, d) = sphere_partials(r, -u, v);
        (p, [d[0] * -1.0, d[1], d[2], d[3] * -1.0, d[4]])
    })
}

/// `(x, y, 0)` with `S_yy = (0, 0, c)` and the rest of order two zero. Only
/// meant for the line `y = 0`, where it is `(x, y, c y^2 / 2)` to order two.
fn graph(x: (f64, f64), y: (f64, f64), c: impl Fn(f64, f64, Side, Side) -> f64 + 'static) -> Fx {
    Fx::new(x, y, move |x, y, xs, ys| {
        (
            Point3::new(x, y, 0.0),
            [X, Y, Vector3::ZERO, Vector3::ZERO, Z * c(x, y, xs, ys)],
        )
    })
}

/// `(x, y, k x y)`.
fn saddle(k: f64, x: (f64, f64), y: (f64, f64)) -> Fx {
    Fx::new(x, y, move |x, y, _, _| {
        (
            Point3::new(x, y, k * x * y),
            [
                Vector3::new(1.0, 0.0, k * y),
                Vector3::new(0.0, 1.0, k * x),
                Vector3::ZERO,
                Vector3::new(0.0, 0.0, k),
                Vector3::ZERO,
            ],
        )
    })
}

/// `S(v, u)` of the saddle: the same surface with its normal reversed.
fn swapped_saddle(k: f64, u: (f64, f64), v: (f64, f64)) -> Fx {
    Fx::new(u, v, move |u, v, _, _| {
        (
            Point3::new(v, u, k * u * v),
            [
                Vector3::new(0.0, 1.0, k * v),
                Vector3::new(1.0, 0.0, k * u),
                Vector3::ZERO,
                Vector3::new(0.0, 0.0, k),
                Vector3::ZERO,
            ],
        )
    })
}

fn flat(x: (f64, f64), y: (f64, f64)) -> Fx {
    graph(x, y, |_, _, _, _| 0.0)
}

/// `(u, g v, 0)`: `|S_u x S_v| = g`.
fn strip(g: f64, u: (f64, f64), v: (f64, f64)) -> Fx {
    Fx::new(u, v, move |u, v, _, _| {
        (
            Point3::new(u, g * v, 0.0),
            [X, Y * g, Vector3::ZERO, Vector3::ZERO, Vector3::ZERO],
        )
    })
}

/// The result, after checking that swapping the sides gives an equal one.
fn run(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    n: usize,
    tolerance: Tolerance,
) -> Result<CurvatureMismatch, GeometryError> {
    let forward = curvature_mismatch(a, b, range, n, tolerance);
    let backward = curvature_mismatch(b, a, range, n, tolerance);
    match (&forward, &backward) {
        (Ok(x), Ok(y)) => assert_eq!(x, y, "the result depends on the order of the sides"),
        (Err(_), Err(_)) => {}
        _ => panic!("only one order failed: {forward:?} and {backward:?}"),
    }
    forward
}

fn value(m: &CurvatureMismatch) -> f64 {
    m.worst.expect("something was compared").value
}

fn cylinder(r: f64, v: (f64, f64)) -> Cylinder {
    Cylinder::new(
        frame(),
        r,
        ParameterRange::FULL_TURN,
        range(v.0, v.1),
        tol(),
    )
    .unwrap()
}

fn cylinder_scale(r: f64) -> NormalScale {
    NormalScale::new(r, r, 1.0).unwrap()
}

// ---- 1. two halves of one sphere ----

#[test]
fn two_halves_of_one_sphere_match() {
    for r in RADII {
        let (upper, lower) = (
            sphere(r, (0.0, TAU), (0.0, H)),
            sphere(r, (0.0, TAU), (-H, 0.0)),
        );
        let path = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
        let a = side(&upper, &path, Left, scale(r));
        let b = side(&lower, &path, Right, scale(r));
        let m = run(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
        assert!(value(&m) <= 1e-13 / r, "{r}: {}", value(&m));
        assert_eq!((m.compared, m.skipped), (33, 0));
    }
}

// ---- 2. sphere against cylinder ----

#[test]
fn a_sphere_against_a_cylinder_of_its_radius_differs_by_one_over_r() {
    for r in RADII {
        let upper = sphere(r, (0.0, TAU), (0.0, H));
        let cyl = cylinder(r, (-r, 0.0));
        let path = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
        let a = side(&upper, &path, Left, scale(r));
        let b = side(&cyl, &path, Right, cylinder_scale(r));
        let m = run(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
        // The sphere bends by 1/r across the equator and the cylinder by 0;
        // both bend by 1/r along it.
        near(value(&m), 1.0 / r, 1e-13 / r);
        assert_eq!((m.compared, m.skipped), (33, 0));
    }
}

// ---- 3. opposite normals ----

#[test]
fn a_surface_and_its_inside_out_copy_measure_the_same() {
    for r in RADII {
        let upper = sphere(r, (0.0, TAU), (0.0, H));
        let lower = mirrored(r, (-TAU, 0.0), (-H, 0.0));
        let forward = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
        let backward = line((0.0, 0.0), (-1.0, 0.0), (0.0, TAU));
        // Left of a path along -u is -v, so the lower half is on the left.
        let a = side(&upper, &forward, Left, scale(r));
        let b = side(&lower, &backward, Left, scale(r));
        let m = run(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
        assert!(value(&m) <= 1e-13 / r, "{r}: {}", value(&m));
    }
}

#[test]
fn an_inside_out_sphere_against_a_cylinder_on_the_same_side() {
    for r in RADII {
        let upper = mirrored(r, (-TAU, 0.0), (0.0, H));
        let cyl = cylinder(r, (-r, 0.0));
        let backward = line((0.0, 0.0), (-1.0, 0.0), (0.0, TAU));
        let forward = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
        // The upper half is on the right of a path along -u.
        let a = side(&upper, &backward, Right, scale(r));
        let b = side(&cyl, &forward, Right, cylinder_scale(r));
        let m = run(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
        near(value(&m), 1.0 / r, 1e-13 / r);
    }
}

// ---- 4. fold ----

#[test]
fn a_surface_folded_back_on_itself_differs_by_twice_the_curvature() {
    for r in RADII {
        let upper = sphere(r, (0.0, TAU), (0.0, H));
        let path = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
        let a = side(&upper, &path, Left, scale(r));
        let m = run(&a, &a, range(0.0, TAU), 33, tol()).unwrap();
        near(value(&m), 2.0 / r, 2e-13 / r);
    }
}

// ---- 5, 6. poles ----

fn meridian_halves() -> (Fx, Fx, Line2) {
    (
        sphere(1.0, (0.0, 1.0), (-H, H)),
        sphere(1.0, (-1.0, 0.0), (-H, H)),
        line((0.0, 0.0), (0.0, 1.0), (-H, H)),
    )
}

#[test]
fn a_meridian_skips_its_two_poles() {
    let (right, left, path) = meridian_halves();
    let a = side(&right, &path, Right, scale(1.0));
    let b = side(&left, &path, Left, scale(1.0));
    let m = run(&a, &b, range(-H, H), 33, tol()).unwrap();
    assert_eq!((m.compared, m.skipped), (31, 2));
    assert!(value(&m) <= 1e-13);
    let m = run(&a, &b, range(-H, H), 3, tol()).unwrap();
    assert_eq!((m.compared, m.skipped), (1, 2));
    // Two samples are both poles: nothing to compare, which is not a match.
    let m = run(&a, &b, range(-H, H), 2, tol()).unwrap();
    assert_eq!((m.worst, m.compared, m.skipped), (None, 0, 2));
}

#[test]
fn a_path_along_a_pole_compares_nothing() {
    let cap = sphere(1.0, (0.0, 1.0), (0.0, H));
    let path = line((0.0, H), (1.0, 0.0), (0.0, 1.0));
    let a = side(&cap, &path, Right, scale(1.0));
    let m = run(&a, &a, range(0.0, 1.0), 33, tol()).unwrap();
    assert_eq!((m.worst, m.compared, m.skipped), (None, 0, 33));
}

// ---- 7. twist ----

#[test]
fn twist_counts_where_the_curvatures_across_agree() {
    // The saddle `(x, y, 3xy)` has `S_xy = (0, 0, 3)` and nothing else of
    // order two, so along the x axis at the origin it twists by 3 and bends
    // by 0 both ways. The plane does neither.
    let (saddle, flat_plane) = (
        saddle(3.0, (-1.0, 1.0), (0.0, 1.0)),
        plane((-1.0, 1.0), (-1.0, 0.0)),
    );
    let path = line((0.0, 0.0), (1.0, 0.0), (-1.0, 1.0));
    let big = NormalScale::new(1.0, 4.0, 4.0).unwrap();
    let a = side(&saddle, &path, Left, big);
    let b = side(&flat_plane, &path, Right, scale(1.0));
    let m = run(&a, &b, range(-1.0, 1.0), 5, tol()).unwrap();
    let worst = m.worst.unwrap();
    assert_eq!((worst.value, worst.parameter), (3.0, 0.0));
}

#[test]
fn a_saddle_against_its_swapped_self_matches() {
    let plain = saddle(3.0, (-1.0, 1.0), (-1.0, 1.0));
    let swapped = swapped_saddle(3.0, (-1.0, 1.0), (-1.0, 1.0));
    let along_y = line((0.0, 0.0), (0.0, 1.0), (-1.0, 1.0));
    let along_u = line((0.0, 0.0), (1.0, 0.0), (-1.0, 1.0));
    let big = NormalScale::new(1.0, 4.0, 4.0).unwrap();
    let a = side(&plain, &along_y, Left, big);
    let b = side(&swapped, &along_u, Left, big);
    let m = run(&a, &b, range(-1.0, 1.0), 9, tol()).unwrap();
    assert!(value(&m) <= 1e-13, "{}", value(&m));
}

// ---- 8. where the worst is ----

#[test]
fn the_worst_sample_is_reported_with_its_parameter() {
    let peak = graph((0.0, 1.0), (0.0, 1.0), |x, _, _, _| 2.0 - (x - 0.5).abs());
    let flat_plane = plane((0.0, 1.0), (-1.0, 0.0));
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&peak, &path, Left, scale(1.0));
    let b = side(&flat_plane, &path, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    // 0, 0.25, 0.5, 0.75, 1 give 1.5, 1.75, 2, 1.75, 1.5.
    let worst = m.worst.unwrap();
    assert_eq!((worst.value, worst.parameter), (2.0, 0.5));
}

#[test]
fn a_tie_goes_to_the_first_sample() {
    let steady = graph((0.0, 1.0), (0.0, 1.0), |_, _, _, _| 1.5);
    let flat_plane = plane((0.0, 1.0), (-1.0, 0.0));
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&steady, &path, Left, scale(1.0));
    let b = side(&flat_plane, &path, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    let worst = m.worst.unwrap();
    assert_eq!((worst.value, worst.parameter), (1.5, 0.0));
}

// ---- 9. different parameter speeds ----

#[test]
fn different_parameter_speeds_do_not_matter() {
    for r in RADII {
        // `u = s + s^2 / 4`, so `S_s = S_u (1 + s/2)` and
        // `S_ss = S_uu (1 + s/2)^2 + S_u / 2` by the chain rule.
        let fast = Fx::new((0.0, 1.0), (0.0, H), move |s, v, _, _| {
            let g = 1.0 + s / 2.0;
            let (p, d) = sphere_partials(r, s + s * s / 4.0, v);
            (
                p,
                [d[0] * g, d[1], d[2] * (g * g) + d[0] * 0.5, d[3] * g, d[4]],
            )
        });
        let plain = sphere(r, (0.0, 1.25), (-H, 0.0));
        let mine = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
        let theirs = Path::new((0.0, 1.0), &[], |t, _| {
            ((t + t * t / 4.0, 0.0), (1.0 + t / 2.0, 0.0))
        });
        let a = side(&fast, &mine, Left, NormalScale::new(r, 1.5 * r, r).unwrap());
        let b = side(&plain, &theirs, Right, scale(r));
        let m = run(&a, &b, range(0.0, 1.0), 17, tol()).unwrap();
        assert!(value(&m) <= 1e-13 / r, "{r}: {}", value(&m));
        assert_eq!(m.compared, 17);
    }
}

// ---- 10, 11. along a break, and the line slack ----

/// `c` is 5 below `y = 0` and 2 above.
fn stepped(domain: (f64, f64)) -> Fx {
    graph(domain, domain, |_, y, _, ys| {
        if y < 0.0 || (y == 0.0 && ys == Side::Before) {
            5.0
        } else {
            2.0
        }
    })
    .breaks(&[], &[0.0])
}

#[test]
fn a_path_along_a_break_uses_the_side_asked_for() {
    let step = stepped((-1.0, 1.0));
    let flat_plane = plane((-1.0, 1.0), (-1.0, 1.0));
    let path = line((0.0, 0.0), (1.0, 0.0), (-1.0, 1.0));
    let (above, below) = (
        side(&step, &path, Left, scale(1.0)),
        side(&step, &path, Right, scale(1.0)),
    );
    let plane_left = side(&flat_plane, &path, Left, scale(1.0));
    let plane_right = side(&flat_plane, &path, Right, scale(1.0));
    // 2 above and 5 below: 3 between the two sides of the one surface.
    let m = run(&above, &below, range(-1.0, 1.0), 5, tol()).unwrap();
    assert_eq!(value(&m), 3.0);
    // The plane is flat on its own side, so the value is the curvature of
    // the step side: the left side of the path is above.
    let m = run(&above, &plane_right, range(-1.0, 1.0), 5, tol()).unwrap();
    assert_eq!(value(&m), 2.0);
    let m = run(&below, &plane_left, range(-1.0, 1.0), 5, tol()).unwrap();
    assert_eq!(value(&m), 5.0);
}

#[test]
fn a_path_within_the_line_slack_of_a_break_is_on_it() {
    // The domain ends are 4 and -4, so the slack is `1e-10 * 4`.
    let slack: f64 = 1e-10 * 4.0;
    let step = stepped((-4.0, 4.0));
    let flat_plane = plane((-4.0, 4.0), (-4.0, 4.0));
    let at = |y0: f64| {
        let path = line((0.0, y0), (1.0, 0.0), (-1.0, 1.0));
        let a = side(&step, &path, Right, scale(1.0));
        let b = side(&flat_plane, &path, Left, scale(1.0));
        run(&a, &b, range(-1.0, 1.0), 3, tol()).map(|m| value(&m))
    };
    assert_eq!(at(0.0).unwrap(), 5.0);
    assert_eq!(at(slack.next_down()).unwrap(), 5.0);
    assert_eq!(at(slack).unwrap(), 5.0);
    // Just past the slack the path is above the break, and `Right` of it is
    // then the side with 2.
    assert_eq!(at(slack.next_up()).unwrap(), 2.0);
    // The same on the other side.
    assert_eq!(at(-slack).unwrap(), 5.0);
    assert_eq!(at((-slack).next_down()).unwrap(), 5.0);
}

#[test]
fn a_path_just_past_a_domain_end_is_clamped_up_to_the_slack() {
    let slack: f64 = 1e-10 * 4.0;
    let step = stepped((-4.0, 4.0));
    let flat_plane = plane((-4.0, 4.0), (-4.0, 4.0));
    let at = |y0: f64| {
        let path = line((0.0, y0), (1.0, 0.0), (-1.0, 1.0));
        let a = side(&step, &path, Right, scale(1.0));
        let b = side(&flat_plane, &path, Left, scale(1.0));
        curvature_mismatch(&a, &b, range(-1.0, 1.0), 3, tol())
    };
    assert_eq!(value(&at(4.0 + slack / 2.0).unwrap()), 2.0);
    let far = 4.0 + 2.0 * slack;
    match at(far).unwrap_err() {
        GeometryError::ParameterOutOfDomain { parameter, domain } => {
            assert_eq!(parameter, far);
            assert_eq!(domain, range(-4.0, 4.0));
        }
        other => panic!("{other:?}"),
    }
}

// ---- 12. across a break ----

/// 0 up to `x = 0.3`, then a spike 0.01 wide that starts at 3.
fn spike(x: f64, xs: Side) -> f64 {
    if x < 0.3 || (x == 0.3 && xs == Side::Before) {
        0.0
    } else {
        (3.0 - 300.0 * (x - 0.3)).max(0.0)
    }
}

#[test]
fn a_spike_between_samples_is_found_by_cutting_at_the_break() {
    let narrow = graph((-4.0, 4.0), (0.0, 1.0), |x, _, xs, _| spike(x, xs)).breaks(&[0.3], &[]);
    let flat_plane = plane((-4.0, 4.0), (-1.0, 0.0));
    let path = line((0.0, 0.0), (1.0, 0.0), (-4.0, 4.0));
    let a = side(&narrow, &path, Left, scale(1.0));
    let b = side(&flat_plane, &path, Right, scale(1.0));
    let m = run(&a, &b, range(-4.0, 4.0), 2, tol()).unwrap();
    // Two pieces of two samples. The cut is within 4e-15 of the break, and
    // the slope is 300.
    near(value(&m), 3.0, 1e-9);
    assert_eq!((m.compared, m.skipped), (4, 0));
}

// ---- 13. a break shared by two parameterisations ----

#[test]
fn a_shared_break_is_one_cut_whatever_the_parameters() {
    for (at, g) in [(0.3, 3.0), (0.7, 0.1), (1.1, 7.0)] {
        let first = graph((0.0, 2.0), (0.0, 1.0), move |x, _, xs, _| {
            if x < at || (x == at && xs == Side::Before) {
                1.0
            } else {
                9.0
            }
        })
        .breaks(&[at], &[]);
        // `u = x / g`, so `S_u = g S_x`, and the breaks are in `u`.
        let ub = at / g;
        let second = Fx::new((0.0, 2.0 / g), (-1.0, 0.0), move |u, v, us, _| {
            let c = if u < ub || (u == ub && us == Side::Before) {
                1.0
            } else {
                9.0
            };
            (
                Point3::new(g * u, v, 0.0),
                [X * g, Y, Vector3::ZERO, Vector3::ZERO, Z * c],
            )
        })
        .breaks(&[ub], &[]);
        let mine = line((0.0, 0.0), (1.0, 0.0), (0.0, 2.0));
        let theirs = Path::new((0.0, 2.0), &[], move |t, _| ((t / g, 0.0), (1.0 / g, 0.0)));
        let a = side(&first, &mine, Left, scale(1.0));
        let b = side(
            &second,
            &theirs,
            Right,
            NormalScale::new(1.0, g, 1.0).unwrap(),
        );
        let m = run(&a, &b, range(0.0, 2.0), 7, tol()).unwrap();
        assert_eq!(m.compared, 14, "{at} {g}");
        assert_eq!(value(&m), 0.0, "{at} {g}");
    }
}

// ---- 14. a path that turns ----

#[test]
fn a_circle_is_cut_where_it_crosses_the_breaks() {
    // `z = (x - 0.3)+^2 + y+^2`: smooth to first order across both breaks.
    let positive = |x: f64, s: Side, at: f64| x > at || (x == at && s == Side::After);
    let bent = Fx::new((-2.0, 2.0), (-2.0, 2.0), move |x, y, xs, ys| {
        let (px, py) = (positive(x, xs, 0.3), positive(y, ys, 0.0));
        let (dx, dy) = ((x - 0.3).max(0.0), y.max(0.0));
        (
            Point3::new(x, y, dx * dx + dy * dy),
            [
                Vector3::new(1.0, 0.0, 2.0 * dx),
                Vector3::new(0.0, 1.0, 2.0 * dy),
                Vector3::new(0.0, 0.0, if px { 2.0 } else { 0.0 }),
                Vector3::ZERO,
                Vector3::new(0.0, 0.0, if py { 2.0 } else { 0.0 }),
            ],
        )
    })
    .breaks(&[0.3], &[0.0]);
    let circle = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.2, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    let big = NormalScale::new(1.0, 4.0, 4.0).unwrap();
    let a = side(&bent, &circle, Left, big);
    let b = side(&bent, &circle, Right, big);
    // Crossings of `x = 0.3` at `acos(0.25)` and `2π - acos(0.25)`, and of
    // `y = 0` at π. The start and the end are on `y = 0` and are not crossings.
    let m = run(&a, &b, ParameterRange::FULL_TURN, 9, tol()).unwrap();
    assert_eq!((m.compared, m.skipped), (36, 0));
}

// ---- 15, 16. crossings and path breaks ----

#[test]
fn a_crossing_at_a_path_break_is_not_cut_twice() {
    // Straight to `(0.3, 0)` at `t = 0.5`, then straight up and right.
    let kinked = Path::new((0.0, 1.0), &[0.5], |t, s| {
        if t < 0.5 || (t == 0.5 && s == Side::Before) {
            ((0.6 * t, 0.0), (0.6, 0.0))
        } else {
            ((0.3 + 0.6 * (t - 0.5), t - 0.5), (0.6, 1.0))
        }
    });
    let pieces = |bend: f64| {
        let surface = flat((-1.0, 2.0), (-1.0, 2.0)).breaks(&[bend], &[]);
        let other = plane((-1.0, 2.0), (-1.0, 2.0));
        let a = side(&surface, &kinked, Left, scale(1.0));
        let b = side(&other, &kinked, Right, scale(1.0));
        run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap().compared / 5
    };
    assert_eq!(pieces(0.3), 2);
    assert_eq!(pieces(0.3 + 1e-13), 2);
    assert_eq!(pieces(0.3 + 1e-9), 3);
}

#[test]
fn several_crossings_at_one_cut_are_one_cut() {
    for centre in [0.0, 8000.0] {
        for slope in [0.01, 1.0, 50.0] {
            let diagonal = Path::new((centre - 1.0, centre + 1.0), &[], move |t, _| {
                let d = t - centre;
                ((0.3 + d, 0.3 + slope * d), (1.0, slope))
            });
            let surface = flat((-2.0, 2.0), (-100.0, 100.0)).breaks(&[0.3], &[0.3]);
            let other = plane((-2.0, 2.0), (-100.0, 100.0));
            let a = side(&surface, &diagonal, Left, scale(1.0));
            let b = side(&other, &diagonal, Right, scale(1.0));
            let m = run(&a, &b, range(centre - 1.0, centre + 1.0), 3, tol()).unwrap();
            assert_eq!(m.compared, 6, "{centre} {slope}");
        }
    }
}

#[test]
fn a_crossing_within_the_cut_slack_of_a_path_break_is_that_break() {
    // Steep: the path reaches `u = 0.3` at `t = 0.5 - 4e-13`, which is inside
    // the cut slack of its own break at 0.5 (`1e-12 * 0.501`) but 4e-10 from
    // the line, outside the line slack (`1e-10 * 2`).
    let steep = Path::new((0.499, 0.501), &[0.5], |t, _| {
        ((0.3 + 1000.0 * (t - 0.5 + 4e-13), 0.0), (1000.0, 0.0))
    });
    let surface = flat((-2.0, 2.0), (-1.0, 1.0)).breaks(&[0.3], &[]);
    let other = plane((-2.0, 2.0), (-1.0, 1.0));
    let a = side(&surface, &steep, Left, scale(1.0));
    let b = side(&other, &steep, Right, scale(1.0));
    let m = run(&a, &b, range(0.499, 0.501), 5, tol()).unwrap();
    assert_eq!(m.compared, 10);
}

// ---- 17, 18, 19, 20. gaps and undefined normals ----

#[test]
fn a_gap_is_an_error_at_the_tolerance_and_not_below_it() {
    let tolerance = Tolerance::new(0.25, 1e-11).unwrap();
    let (first, second) = (
        plane((0.0, 1.0), (-1.0, 1.0)),
        plane((0.0, 1.0), (-1.0, 1.0)),
    );
    let at = |g: f64| {
        let (mine, theirs) = (
            line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0)),
            line((0.0, g), (1.0, 0.0), (0.0, 1.0)),
        );
        let a = side(&first, &mine, Left, scale(1.0));
        let b = side(&second, &theirs, Right, scale(1.0));
        curvature_mismatch(&a, &b, range(0.0, 1.0), 4, tolerance)
    };
    assert!(at(0.25_f64.next_down()).is_ok());
    assert_eq!(
        at(0.25).unwrap_err(),
        GeometryError::BoundaryGap {
            parameter: 0.0,
            gap: 0.25
        }
    );
    assert_eq!(
        at(0.25_f64.next_up()).unwrap_err(),
        GeometryError::BoundaryGap {
            parameter: 0.0,
            gap: 0.25_f64.next_up()
        }
    );
}

#[test]
fn paths_that_run_opposite_ways_fail_at_the_first_sample() {
    let surface = plane((0.0, 1.0), (-1.0, 1.0));
    let (forward, backward) = (
        line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0)),
        line((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0)),
    );
    let a = side(&surface, &forward, Left, scale(1.0));
    let b = side(&surface, &backward, Right, scale(1.0));
    assert_eq!(
        curvature_mismatch(&a, &b, range(0.0, 1.0), 9, tol()).unwrap_err(),
        GeometryError::BoundaryGap {
            parameter: 0.0,
            gap: 1.0
        }
    );
}

#[test]
fn a_gap_is_found_at_a_pole_before_the_normal_rule() {
    let cap = sphere(1.0, (0.0, 1.0), (0.0, H));
    let moved = Fx::new((0.0, 1.0), (0.0, H), |u, v, _, _| {
        let (p, d) = sphere_partials(1.0, u, v);
        (Point3::new(p.x + 1.0, p.y, p.z), d)
    });
    let path = line((0.0, H), (1.0, 0.0), (0.0, 1.0));
    let a = side(&cap, &path, Right, scale(1.0));
    let b = side(&moved, &path, Left, scale(1.0));
    let error = curvature_mismatch(&a, &b, range(0.0, 1.0), 5, tol()).unwrap_err();
    assert!(
        matches!(error, GeometryError::BoundaryGap { parameter, gap } if parameter == 0.0 && (gap - 1.0).abs() < 1e-12),
        "{error:?}"
    );
}

#[test]
fn the_normal_rule_is_applied_at_its_threshold_on_each_side() {
    // `|S_u x S_v| = g`; the rule is `g * 4 <= 1 * 2 * 8`, so the limit is 4.
    let tolerance = Tolerance::new(1.0, 1e-11).unwrap();
    let scale = NormalScale::new(4.0, 2.0, 8.0).unwrap();
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let sure = strip(100.0, (0.0, 1.0), (-1.0, 1.0));
    for (g, compared) in [(4.0_f64.next_down(), 0), (4.0, 0), (4.0_f64.next_up(), 5)] {
        let near_limit = strip(g, (0.0, 1.0), (-1.0, 1.0));
        let a = side(&near_limit, &path, Left, scale);
        let b = side(&sure, &path, Right, scale);
        let m = run(&a, &b, range(0.0, 1.0), 5, tolerance).unwrap();
        assert_eq!((m.compared, m.skipped), (compared, 5 - compared), "{g}");
        assert_eq!(m.worst.is_some(), compared > 0, "{g}");
        // The same with the sides the other way round.
        let m = run(&b, &a, range(0.0, 1.0), 5, tolerance).unwrap();
        assert_eq!((m.compared, m.skipped), (compared, 5 - compared), "{g}");
    }
}

#[test]
fn a_path_with_no_direction_is_skipped() {
    let surface = flat((0.0, 1.0), (0.0, 1.0));
    let other = plane((0.0, 1.0), (-1.0, 0.0));
    // `(t^2, 0)` stands still at `t = 0`.
    let slow = Path::new((0.0, 1.0), &[], |t, _| ((t * t, 0.0), (2.0 * t, 0.0)));
    let a = side(&surface, &slow, Left, scale(1.0));
    let b = side(&other, &slow, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    assert_eq!((m.compared, m.skipped), (4, 1));
}

// ---- 21. counts ----

#[test]
fn fewer_than_two_samples_count_as_two_and_three_is_one_more() {
    let surface = flat((0.0, 1.0), (0.0, 1.0));
    let other = plane((0.0, 1.0), (-1.0, 0.0));
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&surface, &path, Left, scale(1.0));
    let b = side(&other, &path, Right, scale(1.0));
    let two = run(&a, &b, range(0.0, 1.0), 2, tol()).unwrap();
    assert_eq!(two.compared, 2);
    for n in [0, 1] {
        assert_eq!(run(&a, &b, range(0.0, 1.0), n, tol()).unwrap(), two);
    }
    assert_eq!(run(&a, &b, range(0.0, 1.0), 3, tol()).unwrap().compared, 3);
}

#[test]
fn doubling_the_samples_never_lowers_the_result() {
    // A peak of width 0.4 at 0.37, off the grid of every count tried.
    let peak = graph((0.0, 1.0), (0.0, 1.0), |x, _, _, _| {
        (1.0 - 5.0 * (x - 0.37).abs()).max(0.0)
    });
    let other = plane((0.0, 1.0), (-1.0, 0.0));
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&peak, &path, Left, scale(1.0));
    let b = side(&other, &path, Right, scale(1.0));
    let worst = |n: usize| value(&run(&a, &b, range(0.0, 1.0), n, tol()).unwrap());
    for n in [2, 3, 5, 9, 17] {
        assert!(worst(2 * n - 1) >= worst(n), "{n}");
    }
    // At 5 samples the nearest is 0.25: 1 - 5 * 0.12 = 0.4. At 9 it is 0.375.
    near(worst(5), 0.4, 1e-12);
    near(worst(9), 1.0 - 5.0 * 0.005, 1e-12);
}

// ---- 22. range ----

#[test]
fn a_range_past_a_path_is_refused_with_that_domain() {
    let surface = plane((-1.0, 3.0), (-1.0, 1.0));
    let (short, other) = (
        line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0)),
        line((0.0, 0.0), (1.0, 0.0), (0.2, 2.0)),
    );
    let a = side(&surface, &short, Left, scale(1.0));
    let b = side(&surface, &other, Right, scale(1.0));
    let error =
        |start: f64, end: f64| curvature_mismatch(&a, &b, range(start, end), 5, tol()).unwrap_err();
    let out = |parameter: f64, d: (f64, f64)| GeometryError::ParameterOutOfDomain {
        parameter,
        domain: range(d.0, d.1),
    };
    // Past the end of `a` only.
    assert_eq!(error(0.5, 1.5), out(1.5, (0.0, 1.0)));
    // Past the start of `b` only.
    assert_eq!(error(0.1, 0.9), out(0.1, (0.2, 2.0)));
    // The start is checked before the end, `a` before `b`.
    assert_eq!(error(0.1, 1.5), out(0.1, (0.2, 2.0)));
    assert_eq!(error(-0.5, 3.0), out(-0.5, (0.0, 1.0)));
    // Exactly the shared part is fine.
    assert!(curvature_mismatch(&a, &b, range(0.2, 1.0), 5, tol()).is_ok());
}

// ---- 24. moved and turned ----

#[test]
fn a_moved_and_turned_pair_gives_the_same_answer() {
    let r = 2.0;
    let frame = Frame::new(
        Point3::new(100.0, -200.0, 300.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let (fx, fy, fz, origin) = (
        frame.x_axis(),
        frame.y_axis(),
        frame.z_axis(),
        frame.origin(),
    );
    let put = move |v: Vector3| fx * v.x + fy * v.y + fz * v.z;
    let upper = Fx::new((0.0, TAU), (0.0, H), move |u, v, _, _| {
        let (p, d) = sphere_partials(r, u, v);
        let at = origin + put(Vector3::new(p.x, p.y, p.z));
        (at, [put(d[0]), put(d[1]), put(d[2]), put(d[3]), put(d[4])])
    });
    let cyl = Cylinder::new(frame, r, ParameterRange::FULL_TURN, range(-r, 0.0), tol()).unwrap();
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, TAU));
    let a = side(&upper, &path, Left, scale(r));
    let b = side(&cyl, &path, Right, cylinder_scale(r));
    let m = run(&a, &b, range(0.0, TAU), 33, tol()).unwrap();
    near(value(&m), 1.0 / r, 1e-12);
}

// ---- 25. errors ----

#[test]
fn errors_from_a_surface_pass_through_and_the_first_side_wins() {
    let first = GeometryError::UnsupportedDerivativeOrder {
        requested: 2,
        max: 1,
    };
    let second = GeometryError::Overflow;
    let good = flat((0.0, 1.0), (0.0, 1.0));
    let weak = flat((0.0, 1.0), (-1.0, 0.0)).failing(first);
    let weaker = flat((0.0, 1.0), (-1.0, 0.0)).failing(second);
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&weak, &path, Right, scale(1.0));
    let b = side(&weaker, &path, Right, scale(1.0));
    let c = side(&good, &path, Left, scale(1.0));
    assert_eq!(
        curvature_mismatch(&a, &b, range(0.0, 1.0), 5, tol()).unwrap_err(),
        first
    );
    assert_eq!(
        curvature_mismatch(&b, &a, range(0.0, 1.0), 5, tol()).unwrap_err(),
        second
    );
    assert_eq!(
        curvature_mismatch(&c, &a, range(0.0, 1.0), 5, tol()).unwrap_err(),
        first
    );
    assert_eq!(
        curvature_mismatch(&a, &c, range(0.0, 1.0), 5, tol()).unwrap_err(),
        first
    );
}

#[test]
fn the_gap_error_says_where_and_how_far() {
    assert_eq!(
        GeometryError::BoundaryGap {
            parameter: 0.25,
            gap: 0.5
        }
        .to_string(),
        "the two sides of the boundary are 0.5 mm apart at parameter 0.25"
    );
}

// ---- each axis, each side and each end on its own ----

/// `c` is 5 for `x < 0` and 2 for `x > 0`, bent along `x`: the stepped surface
/// with `u` and `v` in each other's place.
fn stepped_in_u() -> Fx {
    Fx::new((-1.0, 1.0), (-1.0, 1.0), |u, v, us, _| {
        let c = if u < 0.0 || (u == 0.0 && us == Side::Before) {
            5.0
        } else {
            2.0
        };
        (
            Point3::new(u, v, c * u * u / 2.0),
            [
                Vector3::new(1.0, 0.0, c * u),
                Y,
                Vector3::new(0.0, 0.0, c),
                Vector3::ZERO,
                Vector3::ZERO,
            ],
        )
    })
    .breaks(&[0.0], &[])
}

#[test]
fn a_path_along_a_u_break_uses_the_side_asked_for() {
    let step = stepped_in_u();
    let flat_plane = plane((-1.0, 1.0), (-1.0, 1.0));
    // The left of `+v` is `-u`, where the curvature is 5. Of `-v` it is `+u`.
    for (velocity, interior, expected) in [
        (1.0, Left, 5.0),
        (1.0, Right, 2.0),
        (-1.0, Left, 2.0),
        (-1.0, Right, 5.0),
    ] {
        let path = line((0.0, 0.0), (0.0, velocity), (-1.0, 1.0));
        let other = if interior == Left { Right } else { Left };
        let a = side(&step, &path, interior, scale(1.0));
        let b = side(&flat_plane, &path, other, scale(1.0));
        let m = run(&a, &b, range(-1.0, 1.0), 5, tol()).unwrap();
        assert_eq!(value(&m), expected, "{velocity} {interior:?}");
    }
}

#[test]
fn a_path_along_a_break_may_stop_at_its_midpoint() {
    // `t^3` has no speed at 0, the midpoint of the range. The two sides of the
    // break still differ by `5 - 2`.
    for along_u in [true, false] {
        for sign in [1.0, -1.0] {
            let path = Path::new((-1.0, 1.0), &[], move |t, _| {
                let (x, dx) = (sign * t * t * t, sign * 3.0 * t * t);
                if along_u {
                    ((x, 0.0), (dx, 0.0))
                } else {
                    ((0.0, x), (0.0, dx))
                }
            });
            let step = if along_u {
                stepped((-1.0, 1.0))
            } else {
                stepped_in_u()
            };
            let left = side(&step, &path, Left, scale(1.0));
            let right = side(&step, &path, Right, scale(1.0));
            let m = run(&left, &right, range(-1.0, 1.0), 4, tol()).unwrap();
            assert_eq!(value(&m), 3.0, "{along_u} {sign}");
        }
    }
}

#[test]
fn a_path_with_no_direction_on_one_side_only_is_skipped() {
    let flat_plane = plane((-1.0, 1.0), (-1.0, 1.0));
    let moving = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let stopped = Path::new((0.0, 1.0), &[], |t, _| {
        ((t, 0.0), (if t == 0.0 { 0.0 } else { 1.0 }, 0.0))
    });
    let a = side(&flat_plane, &moving, Left, scale(1.0));
    let b = side(&flat_plane, &stopped, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    assert_eq!((m.compared, m.skipped), (4, 1));
}

#[test]
fn each_side_is_judged_by_its_own_scale() {
    // `|S_u x S_v| = 1` on both. With tolerance 1 and scale `(4, 1, 1)` the
    // limit is 1/4, with `(1, 1, 1)` it is 1, where the normal is undefined.
    let flat_surface = flat((0.0, 1.0), (-1.0, 1.0));
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let t = Tolerance::new(1.0, 1e-11).unwrap();
    let (good, bad) = (
        NormalScale::new(4.0, 1.0, 1.0).unwrap(),
        NormalScale::new(1.0, 1.0, 1.0).unwrap(),
    );
    for (of_a, of_b, expected) in [
        (good, good, (3, 0)),
        (good, bad, (0, 3)),
        (bad, good, (0, 3)),
    ] {
        let a = side(&flat_surface, &path, Left, of_a);
        let b = side(&flat_surface, &path, Right, of_b);
        let m = run(&a, &b, range(0.0, 1.0), 3, t).unwrap();
        assert_eq!((m.compared, m.skipped), expected);
    }
}

#[test]
fn a_difference_too_large_for_an_f64_is_an_error() {
    // Each curvature fits, and their difference does not.
    let up = graph((0.0, 1.0), (-1.0, 1.0), |_, _, _, _| f64::MAX);
    let down = graph((0.0, 1.0), (-1.0, 1.0), |_, _, _, _| -f64::MAX);
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&up, &path, Left, scale(1.0));
    let b = side(&down, &path, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 3, tol());
    assert_eq!(m.unwrap_err(), GeometryError::Overflow);
}

#[test]
fn each_piece_uses_the_path_direction_from_inside_it() {
    // `z = 3 x y` twice, with the boundary along `x`. The second surface has
    // `y = v` up to `u = 0` and `y = v + u` after, so its path turns there
    // although the line in space does not. The last sample before the turn
    // needs the direction from before it.
    let plain = saddle(3.0, (-1.0, 1.0), (-1.0, 1.0));
    let sheared = Fx::new((-1.0, 1.0), (-2.0, 2.0), |u, v, us, _| {
        let k = if u < 0.0 || (u == 0.0 && us == Side::Before) {
            0.0
        } else {
            1.0
        };
        let (x, y) = (u, v + k * u);
        (
            Point3::new(x, y, 3.0 * x * y),
            [
                Vector3::new(1.0, k, 3.0 * (y + k * x)),
                Vector3::new(0.0, 1.0, 3.0 * x),
                Vector3::new(0.0, 0.0, 6.0 * k),
                Vector3::new(0.0, 0.0, 3.0),
                Vector3::ZERO,
            ],
        )
    })
    .breaks(&[0.0], &[]);
    let straight = line((0.0, 0.0), (1.0, 0.0), (-1.0, 1.0));
    let turning = Path::new((-1.0, 1.0), &[0.0], |t, s| {
        if t < 0.0 || (t == 0.0 && s == Side::Before) {
            ((t, 0.0), (1.0, 0.0))
        } else {
            ((t, -t), (1.0, -1.0))
        }
    });
    let a = side(&plain, &straight, Left, scale(1.0));
    let b = side(&sheared, &turning, Right, scale(1.0));
    let m = run(&a, &b, range(-1.0, 1.0), 3, tol()).unwrap();
    assert!(value(&m) <= 1e-12, "{}", value(&m));
    assert_eq!(m.compared, 6);
}

#[test]
fn the_line_slack_uses_the_larger_end_whichever_it_is() {
    // The domain is `[-4, 1]`, so the slack is `4e-10` as for `[-4, 4]`.
    let slack: f64 = 1e-10 * 4.0;
    let step = stepped((-4.0, 1.0));
    let flat_plane = plane((-4.0, 1.0), (-4.0, 1.0));
    for (y0, expected) in [(slack, 5.0), (slack.next_up(), 2.0)] {
        let path = line((0.0, y0), (1.0, 0.0), (-1.0, 1.0));
        let a = side(&step, &path, Right, scale(1.0));
        let b = side(&flat_plane, &path, Left, scale(1.0));
        let m = run(&a, &b, range(-1.0, 1.0), 3, tol()).unwrap();
        assert_eq!(value(&m), expected);
    }
}

#[test]
fn the_cut_slack_uses_the_larger_end_whichever_it_is() {
    // The range starts at -1000, so crossings within 1e-9 are one cut. Those
    // of `u = 0` and `v = 0` here are 5e-10 apart, then 2e-9.
    let flat_surface = flat((-2000.0, 2000.0), (-2000.0, 2000.0)).breaks(&[0.0], &[0.0]);
    let flat_plane = plane((-2000.0, 2000.0), (-2000.0, 2000.0));
    for (apart, pieces) in [(5e-10, 2), (2e-9, 3)] {
        let path = line((0.0, apart), (1.0, 1.0), (-1000.0, 0.5));
        let a = side(&flat_surface, &path, Left, scale(1.0));
        let b = side(&flat_plane, &path, Right, scale(1.0));
        let m = run(&a, &b, range(-1000.0, 0.5), 3, tol()).unwrap();
        assert_eq!(m.compared, 3 * pieces);
    }
}

#[test]
fn a_path_that_dips_across_a_break_for_two_intervals_is_cut_twice() {
    // `v = (t - 0.53)^2 - w^2` is below 0 for `|t - 0.53| < w`. On `[0, 1]` the
    // search steps by 1/64, so it sees `w = 1.5 / 64`.
    let w = 1.5 / 64.0;
    let flat_surface = flat((0.0, 1.0), (-1.0, 1.0)).breaks(&[], &[0.0]);
    let flat_plane = plane((0.0, 1.0), (-1.0, 1.0));
    let dip = move |t: f64, _: Side| {
        let x = t - 0.53;
        ((t, x * x - w * w), (1.0, 2.0 * x))
    };
    let path = Path::new((0.0, 1.0), &[], dip);
    let a = side(&flat_surface, &path, Left, scale(1.0));
    let b = side(&flat_plane, &path, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 3, tol()).unwrap();
    assert_eq!(m.compared, 9);
}

#[test]
fn a_break_of_either_path_is_a_cut() {
    let flat_plane = plane((0.0, 1.0), (-1.0, 1.0));
    let whole = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let broken = Path::new((0.0, 1.0), &[0.25], |t, _| ((t, 0.0), (1.0, 0.0)));
    let a = side(&flat_plane, &whole, Left, scale(1.0));
    let b = side(&flat_plane, &broken, Right, scale(1.0));
    // `run` also puts the broken path first.
    let m = run(&a, &b, range(0.0, 1.0), 3, tol()).unwrap();
    assert_eq!(m.compared, 6);
}
