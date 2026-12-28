//! `curvature_mismatch` on NURBS surfaces: the one-sided second derivatives at
//! knots, and rational surfaces against closed forms. Every expected value is
//! worked out by hand in the comment beside it.

use geometry::{
    BoundarySide, CurvatureMismatch, Curve2, Curve2Derivatives, Cylinder, Frame, GeometryError,
    Line2, NormalScale, ParameterRange, PathSide, Plane, Point2, Point3, Surface, Vector2, Vector3,
    curvature_mismatch,
};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsSurface};
use std::f64::consts::FRAC_1_SQRT_2;
use std::f64::consts::FRAC_PI_2 as H;

use PathSide::{Left, Right};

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

/// The knots of one polynomial piece over `[a, b]`.
fn piece(degree: usize, (a, b): (f64, f64)) -> KnotVector {
    let mut t = vec![a; degree + 1];
    t.extend(vec![b; degree + 1]);
    KnotVector::new(degree, t).unwrap()
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

fn line(origin: (f64, f64), velocity: (f64, f64), (a, b): (f64, f64)) -> Line2 {
    Line2::new(
        Point2::new(origin.0, origin.1),
        Vector2::new(velocity.0, velocity.1),
        range(a, b),
    )
    .unwrap()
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

/// The result, after checking that swapping the sides gives an equal one.
fn run(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    n: usize,
) -> Result<CurvatureMismatch, GeometryError> {
    let forward = curvature_mismatch(a, b, range, n, tol());
    let backward = curvature_mismatch(b, a, range, n, tol());
    assert_eq!(
        forward, backward,
        "the result depends on the order of the sides"
    );
    forward
}

fn value(m: &CurvatureMismatch) -> f64 {
    m.worst.expect("something was compared").value
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap()
}

/// A scale that is generous: the undefined-normal rule is not under test.
fn scale(size: f64) -> NormalScale {
    NormalScale::new(size, 4.0 * size, 4.0 * size).unwrap()
}

// ---- 1. one surface, a known jump ----

/// Degree 1 by 2, `v` knots `0, 0, 0, 1, 2, 2, 2`, rows at `y = 0, 1/2, 3/2, 2`
/// and `z = 0, 0, 0, h`. The `y` values are the knot averages, so `y = v`, and
/// `z = h N_3(v) = h (v - 1)^2` for `v >= 1`, else 0.
fn kinked(h: f64) -> NurbsSurface {
    let mut points = Vec::new();
    for x in [0.0, 1.0] {
        for (y, z) in [(0.0, 0.0), (0.5, 0.0), (1.5, 0.0), (2.0, h)] {
            points.push(Point3::new(x, y, z));
        }
    }
    NurbsSurface::new(
        piece(1, (0.0, 1.0)),
        knots(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]),
        points,
        vec![1.0; 8],
    )
    .unwrap()
}

#[test]
fn a_known_jump_in_curvature_at_a_knot() {
    let h = 0.75;
    let surface = kinked(h);
    let path = line((0.0, 1.0), (1.0, 0.0), (0.0, 1.0));
    // `S_vv` is `2h` above `v = 1` and 0 below; `S_v = (0, 1, 0)` on both
    // sides, so the surface is G1 there and the curvatures across differ by
    // `2h`. Along `u` it is straight.
    let above = side(&surface, &path, Left, scale(1.0));
    let below = side(&surface, &path, Right, scale(1.0));
    let m = run(&above, &below, range(0.0, 1.0), 9).unwrap();
    near(value(&m), 2.0 * h, 1e-12);
    assert_eq!((m.compared, m.skipped), (9, 0));
}

#[test]
fn no_jump_when_the_rows_are_level() {
    let surface = kinked(0.0);
    let path = line((0.0, 1.0), (1.0, 0.0), (0.0, 1.0));
    let above = side(&surface, &path, Left, scale(1.0));
    let below = side(&surface, &path, Right, scale(1.0));
    let m = run(&above, &below, range(0.0, 1.0), 9).unwrap();
    near(value(&m), 0.0, 1e-13);
}

// ---- 2, 3. Bezier patches ----

/// A bicubic Bezier patch from the rows of its net, row `i` at `u` index `i`.
fn bezier(rows: [[Point3; 4]; 4], u: (f64, f64)) -> NurbsSurface {
    let points = rows.iter().flatten().copied().collect();
    NurbsSurface::new(piece(3, u), piece(3, (0.0, 1.0)), points, vec![1.0; 16]).unwrap()
}

/// Control points at thirds on the strip `x0 <= x <= x0 + 1`, with the height
/// of row `i` given by `z(i, j)`.
fn strip(x0: f64, z: impl Fn(usize, usize) -> f64) -> [[Point3; 4]; 4] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| Point3::new(x0 + i as f64 / 3.0, j as f64 / 3.0, z(i, j)))
    })
}

#[test]
fn flat_patches_side_by_side_match_and_a_raised_third_row_shows_as_6_delta() {
    // A's boundary is its `u = 1` side and B's its `u = 0` side, both the
    // line `x = 0`, running in `+y`. A is on the left of that path, B on the
    // right, and both normals are `+z`.
    let a = bezier(strip(-1.0, |_, _| 0.0), (0.0, 1.0));
    let mine = line((1.0, 0.0), (0.0, 1.0), (0.0, 1.0));
    let theirs = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
    for delta in [0.0, 0.01, 0.5, -0.25] {
        // The third row from the boundary, `i = 2`: `S_uu(0)` is
        // `6 (z0 - 2 z1 + z2) = 6 delta`, `S_u = 3 (P1 - P0) = (1, 0, 0)`.
        let b = bezier(
            strip(0.0, |i, _| if i == 2 { delta } else { 0.0 }),
            (0.0, 1.0),
        );
        let left = side(&a, &mine, Left, scale(1.0));
        let right = side(&b, &theirs, Right, scale(1.0));
        let m = run(&left, &right, range(0.0, 1.0), 17).unwrap();
        near(value(&m), 6.0 * delta.abs(), 1e-12);
        assert_eq!((m.compared, m.skipped), (17, 0));
    }
}

/// A curved net, by hand: `a[i][j]` for rows `i` towards the boundary at 3.
fn curved_rows() -> [[Point3; 4]; 4] {
    let z = [
        [0.1, 0.3, -0.2, 0.0],
        [0.2, 0.5, 0.1, 0.2],
        [0.4, 0.6, 0.3, 0.1],
        [0.3, 0.2, 0.4, 0.5],
    ];
    std::array::from_fn(|i| {
        std::array::from_fn(|j| Point3::new(-1.5 + 0.5 * i as f64, j as f64 / 3.0, z[i][j]))
    })
}

/// The rows of `B` that join `A` with continuity of curvature: `b0 = a3`,
/// `b1 = 2 a3 - a2`, `b2 = 4 a3 - 4 a2 + a1`, and a free `b3`. `bend` is added
/// to `b2`.
fn continued_rows(a: &[[Point3; 4]; 4], bend: f64) -> [[Point3; 4]; 4] {
    let at = |p: Point3, q: Point3, r: Point3, kp: f64, kq: f64, kr: f64| {
        Point3::new(
            kp * p.x + kq * q.x + kr * r.x,
            kp * p.y + kq * q.y + kr * r.y,
            kp * p.z + kq * q.z + kr * r.z,
        )
    };
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let (a1, a2, a3) = (a[1][j], a[2][j], a[3][j]);
            match i {
                0 => a3,
                1 => at(a3, a2, a2, 2.0, -1.0, 0.0),
                2 => {
                    let p = at(a3, a2, a1, 4.0, -4.0, 1.0);
                    Point3::new(p.x, p.y, p.z + bend)
                }
                _ => Point3::new(1.5, j as f64 / 3.0, 0.3 + 0.1 * j as f64),
            }
        })
    })
}

#[test]
fn a_join_by_the_control_point_rule_has_no_mismatch() {
    let rows = curved_rows();
    let a = bezier(rows, (0.0, 1.0));
    let mine = line((1.0, 0.0), (0.0, 1.0), (0.0, 1.0));
    let theirs = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
    // The same join with `B` over `[0, 2]`: the speed across changes, the
    // surface does not.
    for end in [1.0, 2.0] {
        let b = bezier(continued_rows(&rows, 0.0), (0.0, end));
        let left = side(&a, &mine, Left, scale(1.0));
        let right = side(&b, &theirs, Right, scale(1.0));
        let m = run(&left, &right, range(0.0, 1.0), 17).unwrap();
        assert!(value(&m) <= 1e-12, "{end}: {}", value(&m));
    }
}

#[test]
fn breaking_the_control_point_rule_is_seen() {
    // Moving `b2` by 0.3 in `z` changes `S_uu` of `B` by 1.8 and nothing
    // else on the boundary. The join above is 0 to 1e-12, so this shows that
    // the test is able to see a break in the rule.
    let rows = curved_rows();
    let a = bezier(rows, (0.0, 1.0));
    let b = bezier(continued_rows(&rows, 0.3), (0.0, 1.0));
    let mine = line((1.0, 0.0), (0.0, 1.0), (0.0, 1.0));
    let theirs = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
    let left = side(&a, &mine, Left, scale(1.0));
    let right = side(&b, &theirs, Right, scale(1.0));
    let m = run(&left, &right, range(0.0, 1.0), 17).unwrap();
    assert!(value(&m) > 0.5, "{}", value(&m));
}

// ---- 4. rational ----

/// The rational quadratic arc of angle `phi` from `(1, 0)`.
fn arc(phi: f64) -> ([(f64, f64); 3], [f64; 3]) {
    if phi == H {
        return (
            [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
            [1.0, FRAC_1_SQRT_2, 1.0],
        );
    }
    (
        [(1.0, 0.0), (1.0, (phi / 2.0).tan()), (phi.cos(), phi.sin())],
        [1.0, (phi / 2.0).cos(), 1.0],
    )
}

/// A patch of the sphere of radius `r`: longitude `0` to `phi.0` in `u`,
/// latitude `0` to `phi.1` in `v`, as the product of two arcs
/// `r (R X, R Y, Z)`.
fn patch(r: f64, phi: (f64, f64), du: (f64, f64), dv: (f64, f64)) -> NurbsSurface {
    let ((a, wa), (b, wb)) = (arc(phi.0), arc(phi.1));
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for ((x, y), wu) in a.into_iter().zip(wa) {
        for ((c, z), wv) in b.into_iter().zip(wb) {
            points.push(Point3::new(r * (c * x), r * (c * y), r * z));
            weights.push(wu * wv);
        }
    }
    NurbsSurface::new(piece(2, du), piece(2, dv), points, weights).unwrap()
}

/// The angle of the patch's point at `(t, 0)` about the axis: with `(x, y)`
/// that point, `atan2(y, x)`, and the derivative `(x y' - y x') / (x^2 + y^2)`.
struct Angle {
    patch: NurbsSurface,
}

impl Curve2 for Angle {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.patch.u_domain()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        let p = self.patch.evaluate(t, 0.0)?;
        Ok(Point2::new(p.y.atan2(p.x), 0.0))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let d = self.patch.derivatives(t, 0.0, 1)?;
        let (p, su) = (d.point(), d.get(1, 0).unwrap());
        let speed = (p.x * su.y - p.y * su.x) / (p.x * p.x + p.y * p.y);
        Curve2Derivatives::from_fn(self.evaluate(t)?, order, |k| {
            if k == 1 {
                Vector2::new(speed, 0.0)
            } else {
                Vector2::ZERO
            }
        })
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// `r (cos v cos u, cos v sin u, sin v)`, outwards, as a closed form.
struct Sphere {
    r: f64,
    u: ParameterRange,
    v: ParameterRange,
}

impl Surface for Sphere {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Surface + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        self.u
    }

    fn v_domain(&self) -> ParameterRange {
        self.v
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        Ok(self.derivatives(u, v, 0)?.point())
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<geometry::SurfaceDerivatives, GeometryError> {
        self.u.check(u)?;
        self.v.check(v)?;
        let (su, cu, sv, cv, r) = (u.sin(), u.cos(), v.sin(), v.cos(), self.r);
        let point = Point3::new(r * cu * cv, r * su * cv, r * sv);
        geometry::SurfaceDerivatives::from_fn(point, order, |i, j| match (i, j) {
            (1, 0) => Vector3::new(-su * cv, cu * cv, 0.0) * r,
            (0, 1) => Vector3::new(-cu * sv, -su * sv, cv) * r,
            (2, 0) => Vector3::new(-cu * cv, -su * cv, 0.0) * r,
            (1, 1) => Vector3::new(su * sv, -cu * sv, 0.0) * r,
            (0, 2) => Vector3::new(-cu * cv, -su * cv, -sv) * r,
            _ => Vector3::ZERO,
        })
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        let d = self.derivatives(u, v, 0)?.point();
        Vector3::new(d.x, d.y, d.z).normalized()
    }

    fn bounding_box(&self) -> Result<geometry::BoundingBox, GeometryError> {
        Err(GeometryError::NonFiniteBoundingBox)
    }
}

#[test]
fn an_exact_sphere_patch_against_the_closed_form_sphere_matches() {
    for r in [1.0, 7.0, 1e3] {
        for (phi, du, dv) in [
            ((H, H), (0.0, 1.0), (0.0, 1.0)),
            ((2.0, 1.0), (2.0, 5.0), (0.0, 1.0)),
        ] {
            let top = patch(r, phi, du, dv);
            let angle = Angle { patch: top.clone() };
            let along = line((0.0, 0.0), (1.0, 0.0), du);
            let below = Sphere {
                r,
                u: range(-4.0, 4.0),
                v: range(-H, 0.0),
            };
            let size = NormalScale::from_samples(&top, r, range(du.0, du.1), range(dv.0, dv.1), 11)
                .unwrap();
            let a = side(&top, &along, Left, size);
            let b = side(&below, &angle, Right, scale(r));
            let m = run(&a, &b, range(du.0, du.1), 33).unwrap();
            assert!(value(&m) <= 1e-12 / r, "{r} {phi:?}: {}", value(&m));
            assert_eq!((m.compared, m.skipped), (33, 0));
        }
    }
}

#[test]
fn an_exact_sphere_patch_against_a_cylinder_on_its_circle_differs_by_one_over_r() {
    for r in [1.0, 7.0, 1e3] {
        let (phi, du, dv) = ((2.0, 1.0), (2.0, 5.0), (0.0, 1.0));
        let top = patch(r, phi, du, dv);
        let angle = Angle { patch: top.clone() };
        let along = line((0.0, 0.0), (1.0, 0.0), du);
        let cylinder =
            Cylinder::new(frame(), r, ParameterRange::FULL_TURN, range(-r, 0.0), tol()).unwrap();
        let size =
            NormalScale::from_samples(&top, r, range(du.0, du.1), range(dv.0, dv.1), 11).unwrap();
        let a = side(&top, &along, Left, size);
        let b = side(
            &cylinder,
            &angle,
            Right,
            NormalScale::new(r, r, 1.0).unwrap(),
        );
        let m = run(&a, &b, range(du.0, du.1), 33).unwrap();
        near(value(&m), 1.0 / r, 1e-12 / r);
    }
}

// ---- 5. a peak between two knots ----

#[test]
fn a_narrow_span_between_knots_is_not_missed() {
    // Degree 1 in `u` with knots `0.3` and `0.31`: `x = u`, and `f` rises from
    // 0 at 0.3 to 3 at 0.31, then falls to 0 at 1. In `v`, `y = v` and
    // `z = f(u) v^2 / 2` (Bernstein degree 2: `v^2 = B_2`, so rows `0, 0, 1/2`),
    // so `S_vv = (0, 0, f)` and `S_v = (0, 1, 0)` on `v = 0`.
    let f = [0.0, 0.0, 3.0, 0.0];
    let xs = [0.0, 0.3, 0.31, 1.0];
    let mut points = Vec::new();
    for i in 0..4 {
        for (y, g) in [(0.0, 0.0), (0.5, 0.0), (1.0, 0.5)] {
            points.push(Point3::new(xs[i], y, f[i] * g));
        }
    }
    let surface = NurbsSurface::new(
        knots(1, &[0.0, 0.0, 0.3, 0.31, 1.0, 1.0]),
        piece(2, (0.0, 1.0)),
        points,
        vec![1.0; 12],
    )
    .unwrap();
    let flat = Plane::new(frame(), range(0.0, 1.0), range(-1.0, 0.0), tol()).unwrap();
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&surface, &path, Left, scale(1.0));
    let b = side(&flat, &path, Right, scale(1.0));
    // Pieces `[0, 0.3]`, `[0.3, 0.31]`, `[0.31, 1]`, two samples each. Without
    // the cuts the two samples are at 0 and 1 and see nothing.
    let m = run(&a, &b, range(0.0, 1.0), 2).unwrap();
    near(value(&m), 3.0, 1e-9);
    assert_eq!((m.compared, m.skipped), (6, 0));
}
